"""Stage 2: one persons table, disjoint donors, stage coding, within-cohort scaling, lockbox."""
import hashlib
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from . import config as C

ROMAN = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6}


def _num(s):
    """'90+' -> 90, 'Stage IV' -> 4, '3' -> 3, unknown -> NaN."""
    def one(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return np.nan
        t = str(v).strip()
        m = re.search(r"\b(VI|IV|V|I{1,3})\b", t)
        if m and not re.search(r"\d", t):
            return float(ROMAN[m.group(1)])
        m = re.search(r"-?\d+(\.\d+)?", t)
        return float(m.group(0)) if m else np.nan
    return s.map(one).astype(float)


def _apoe4(s):
    def one(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return np.nan
        digits = re.sub(r"[^234]", "", str(v).split(".")[0])
        return float(digits.count("4")) if len(digits) == 2 else np.nan
    return s.map(one).astype(float)


def persons_from_raw(cfg, cohort, d):
    cc = cfg["cohorts"][cohort]
    cols = cc["cols"]
    clin = d["clin"].reindex(d["prot"].index)
    get = lambda k: clin[cols[k]] if cols.get(k) in clin.columns else pd.Series(np.nan, index=clin.index)
    absent = [f"{k}->{v}" for k, v in cols.items() if k not in ("tissue", "bank") and v not in clin.columns]
    if absent:
        raise KeyError(f"{cohort}: clinical columns not found: {absent}. "
                       f"Available: {sorted(d['clin'].columns)[:60]}")
    cerad = _num(get("cerad"))
    if cc["cerad_transform"] == "4_minus":
        cerad = 4 - cerad
    male = {str(x).lower() for x in cc["sex_male"]}
    p = pd.DataFrame({
        "braak": _num(get("braak")),
        "cerad_h": cerad,
        "age": _num(get("age")),
        "sex": get("sex").map(lambda v: np.nan if pd.isna(v) else float(str(v).strip().lower() in male)),
        "pmi": _num(get("pmi")),
        "apoe4": _apoe4(get("apoe")),
        "batch": d["batch"].astype("string"),
        "tissue": d["tissue"].astype("string"),
        "bank": get("bank").astype("string"),
    }, index=d["prot"].index)
    return p


def persons_from_v1(cfg, cohort, d):
    c = d["clin"]
    return pd.DataFrame({
        "braak": c["braak"].astype(float), "cerad_h": c["cerad"].astype(float),
        "age": np.nan, "sex": c["sex"].astype(float), "pmi": c["pmi"].astype(float),
        "apoe4": c["apoe"].astype(float), "batch": pd.Series(pd.NA, index=c.index, dtype="string"),
        "tissue": pd.Series(pd.NA, index=c.index, dtype="string"),
        "bank": pd.Series(pd.NA, index=c.index, dtype="string")}, index=c.index)


def build_persons(cfg, cohort_data, source, log=print):
    """cohort_data: {cohort: dict from io}. Returns (persons, prot dict) with disjoint donors."""
    parts = []
    for cohort, d in cohort_data.items():
        p = persons_from_raw(cfg, cohort, d) if source == "raw" else persons_from_v1(cfg, cohort, d)
        p.insert(0, "individualID", p.index.astype(str))
        p.insert(0, "cohort", cohort)
        p["role"] = cfg["cohorts"][cohort]["role"]
        parts.append(p)
    persons = pd.concat(parts)
    persons.index = persons["cohort"] + "|" + persons["individualID"]

    # 1. shared donors: keep in replication (first listed); drop from discovery
    order = [c for c in cfg["cohorts"] if cfg["cohorts"][c]["role"] == "replication"] + \
            [c for c in cfg["cohorts"] if cfg["cohorts"][c]["role"] != "replication"]
    rank = persons["cohort"].map({c: i for i, c in enumerate(order)})
    persons = persons.assign(_r=rank).sort_values("_r")
    dup = persons["individualID"].duplicated(keep="first")
    shared = persons.loc[persons["individualID"].isin(persons.loc[dup, "individualID"])]
    log(f"shared donors: {int(dup.sum())} rows removed "
        f"({shared.groupby('individualID').cohort.apply(lambda s: '+'.join(s)).value_counts().to_dict()})")
    persons = persons[~dup].drop(columns="_r")
    assert persons["individualID"].is_unique, "individualID not unique across cohorts"

    # 2. stage coding check
    for c, g in persons.groupby("cohort"):
        ok = g[["braak", "cerad_h"]].dropna()
        if len(ok) >= 10:
            r = spearmanr(ok.braak, ok.cerad_h).statistic
            log(f"  {c}: n={len(g)}, Spearman(braak, cerad_h)={r:+.3f} (n={len(ok)})")
            assert r > 0, f"{c}: cerad_h runs the wrong way (Spearman with Braak {r:+.3f})"
        else:
            log(f"  {c}: n={len(g)}, cerad_h not available")

    prot = {c: cohort_data[c]["prot"].loc[g["individualID"].values].set_axis(g.index)
            for c, g in persons.groupby("cohort")}
    return persons, prot


def scale_within(X, how="median_mad"):
    """Per protein: (x - median) / (1.4826 * MAD); NaN kept. Columns with MAD 0 fall back to SD."""
    med = X.median()
    mad = 1.4826 * (X - med).abs().median()
    sd = X.std()
    s = mad.where(mad > 1e-12, sd).replace(0, np.nan)
    return (X - med) / s


# --------------------------------------------------------------------------- lockbox
def _hash_ids(ids):
    return hashlib.sha256("\n".join(sorted(ids)).encode()).hexdigest()


def draw_lockbox(cfg, persons, log=print):
    lb = cfg["lockbox"]
    work = C.path(cfg, "work")
    f = work / "lockbox.json"
    if f.exists():
        rec = json.loads(f.read_text())
        assert _hash_ids(rec["ids"]) == rec["sha256"], "lockbox file was modified"
        log(f"lockbox: reusing {len(rec['ids'])} IDs (sha256 {rec['sha256'][:12]})")
        return rec
    g = persons[persons.cohort == lb["cohort"]]
    strata = [s for s in lb["strata"] if s in g and g[s].notna().any()]
    flag = sorted(set(lb["strata"]) - set(strata))
    key = g[strata].map(str).agg("|".join, axis=1) if strata else pd.Series("all", index=g.index)
    rng = np.random.default_rng(C.seed(cfg, "lockbox"))
    ids = []
    for _, idx in key.groupby(key).groups.items():
        idx = sorted(idx)
        k = int(round(lb["fraction"] * len(idx)))
        ids += list(rng.choice(idx, size=k, replace=False)) if k else []
    rec = dict(ids=sorted(map(str, ids)), sha256=_hash_ids(map(str, ids)), strata=strata,
               strata_missing=flag, seed=C.seed(cfg, "lockbox"))
    work.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(rec, indent=1))
    log(f"lockbox: drew {len(ids)} of {len(g)} {lb['cohort']} people, strata={strata}"
        + (f" (FLAG: {flag} unavailable)" if flag else "") + f"; sha256 {rec['sha256'][:12]}")
    return rec


def apply_lockbox(persons, rec, unlock=False):
    p = persons.copy()
    p.loc[p.index.isin(rec["ids"]), "role"] = "lockbox"
    return p if unlock else p[p.role != "lockbox"]
