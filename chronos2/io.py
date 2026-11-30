"""Stage 1: loading. One row per person, the whole proteome, NaN kept, never z-scored on disk.

Reuses RECIPES, sample_to_individual and clean_covariates from 22sept_DAG2_demo/chronos_regions.py.
Three changes from that script:
  * duplicate gene symbols: keep the row with the fewest missing values (not the first), log UniProt
  * replicate specimens are averaged only within the cohort's primary tissue; people with no
    specimen from that tissue are dropped and logged
  * the whole proteome is returned; the panel is just a column list from the config

`load_v1_bridge` reads the committed 80-protein table instead (smoke tests only, see config.yaml).
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from . import config as C


def chronos_regions(cfg):
    p = C.path(cfg, "chronos_regions")
    spec = importlib.util.spec_from_file_location("chronos_regions", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --------------------------------------------------------------------------- raw matrices
def load_full_proteome(path):
    """GENE|UniProt rows x sample columns -> sample x gene (log2), one row per symbol.
    Returns (X, choice) where choice lists the UniProt picked for every duplicated symbol."""
    sep = "\t" if str(path).endswith((".txt", ".tsv")) else ","
    raw = pd.read_csv(path, index_col=0, sep=sep)
    ids = pd.Index(raw.index.astype(str))
    gene = ids.str.split("|").str[0].str.strip()
    uni = ids.str.split("|").str[1].fillna("").str.strip()
    raw = raw.apply(pd.to_numeric, errors="coerce")
    nmiss = raw.isna().sum(axis=1).values
    df = pd.DataFrame({"gene": gene, "uniprot": uni, "nmiss": nmiss, "row": np.arange(len(raw))})
    df = df[(df.gene != "") & (df.gene.str.lower() != "nan")]
    dup = df[df.gene.duplicated(keep=False)]
    best = df.sort_values(["gene", "nmiss", "row"]).drop_duplicates("gene")
    choice = (dup.merge(best[["gene", "uniprot"]].rename(columns={"uniprot": "kept"}), on="gene")
                 .groupby("gene").agg(candidates=("uniprot", lambda s: ";".join(s)),
                                       kept=("kept", "first"),
                                       nmiss=("nmiss", lambda s: ";".join(map(str, s))))
                 .reset_index())
    X = raw.iloc[best.row.values].copy()
    X.index = best.gene.values
    X = X.T
    X.index = X.index.astype(str)
    return X, choice


def _sample_tissue(sample_ids, assay_path, biospec_path, tissue_col):
    bio = pd.read_csv(biospec_path, dtype=str)
    if tissue_col not in bio.columns:
        return {}
    spec2t = dict(zip(bio["specimenID"].str.strip(), bio[tissue_col].str.strip()))
    bc2spec = {}
    if assay_path and Path(assay_path).exists():
        a = pd.read_csv(assay_path, dtype=str)
        bcol = next((c for c in a.columns if c.lower() == "batchchannel"), None)
        if bcol:
            for s, b in zip(a["specimenID"].str.strip(), a[bcol].astype(str).str.strip()):
                if b not in bc2spec or (s in spec2t and bc2spec[b] not in spec2t):
                    bc2spec[b] = s
    out = {}
    for s in sample_ids:
        spec = s if s in spec2t else bc2spec.get(s)
        if spec in spec2t:
            out[s] = spec2t[spec]
    return out


def collapse_same_tissue(X, s2i, batch, s2t, log):
    """Average replicate specimens per person, only within the cohort's primary tissue."""
    keep = [s for s in X.index if s in s2i]
    tissues = pd.Series({s: s2t.get(s) for s in keep})
    primary = tissues.dropna().mode().iloc[0] if tissues.notna().any() else None
    if primary is not None:
        off = tissues[tissues.notna() & (tissues != primary)].index
        if len(off):
            persons_all = {s2i[s] for s in keep}
            keep = [s for s in keep if s not in set(off)]
            lost = persons_all - {s2i[s] for s in keep}
            log(f"  tissue check: primary={primary}; dropped {len(off)} off-tissue specimens; "
                f"{len(lost)} people had no {primary} specimen and were dropped")
        if tissues.isna().any():
            log(f"  tissue check: {int(tissues.isna().sum())} specimens have no tissue label (kept)")
    else:
        log("  tissue check: no tissue labels found - replicates averaged without a check (FLAG)")
    Xk = X.loc[keep].copy()
    ind = [s2i[s] for s in keep]
    Xi = Xk.groupby(ind).mean()
    b = pd.Series({s2i[s]: batch.get(s) for s in keep}).groupby(level=0).first()
    t = pd.Series({s2i[s]: s2t.get(s) for s in keep}).groupby(level=0).first()
    nrep = pd.Series(ind).value_counts()
    log(f"  {len(Xi)} people; {int((nrep > 1).sum())} with replicate specimens averaged")
    return Xi, b.reindex(Xi.index), t.reindex(Xi.index)


def load_cohort_raw(cfg, cohort, log=print):
    """-> dict(prot=person x gene log2, clin=raw clinical table, batch, tissue, inputs, dup_choice)."""
    cr = chronos_regions(cfg)
    cc = cfg["cohorts"][cohort]
    rec = cr.RECIPES[cc["recipe"]]
    d = C.path(cfg, "data_dir")
    f = {k: d / rec[k] for k in ("prot", "assay", "biospec", "clin")}
    missing = [str(p) for p in f.values() if not p.exists()]
    if missing:
        raise FileNotFoundError(f"{cohort}: raw files not found under {d}:\n  " + "\n  ".join(missing))
    log(f"[{cohort}] loading {f['prot'].name}")
    X, choice = load_full_proteome(f["prot"])
    log(f"  {X.shape[0]} samples x {X.shape[1]} genes; {len(choice)} duplicated symbols resolved by "
        f"fewest-missing")
    s2i, batch = cr.sample_to_individual(list(X.index), f["assay"], f["biospec"])
    if rec.get("batch_from_channel"):
        batch = {s: str(s).split("_")[0][:3] for s in s2i}
    s2t = _sample_tissue(list(X.index), f["assay"], f["biospec"], cc["cols"].get("tissue", "tissue"))
    prot, b, t = collapse_same_tissue(X, s2i, batch, s2t, log)
    clin = pd.read_csv(f["clin"], dtype=str).set_index("individualID")
    clin.index = clin.index.str.strip()
    clin = clin[~clin.index.duplicated()]
    return dict(prot=prot, clin=clin, batch=b, tissue=t, inputs=list(f.values()), dup_choice=choice)


# --------------------------------------------------------------------------- CSV bridge (log2)
def load_csv_bridge(cfg, log=print):
    """The 14 per-variable CSVs (DAG1_in_proteins/DATA) -> per-cohort dicts shaped like
    load_cohort_raw, using expr_raw_log2 (unscaled; v2 does its own within-cohort scaling).
    Still the 80 panel proteins only: no age, batch, tissue or rest-of-proteome."""
    from .harmonise import _apoe4
    cb = cfg["csv_bridge"]
    d = C.path(cfg, "csv_dir")
    files = sorted(d.glob("*.csv"))
    need = {cb["cols"][k] for k in ("braak", "sex", "pmi", "apoe")} | set(cb["cerad_by_cohort"].values())
    missing = [v for v in need if not (d / f"{v}.csv").exists()]
    if missing:
        raise FileNotFoundError(f"CSV bridge: {missing} not found in {d}")
    X_parts, V = [], {}
    for f in files:
        v = f.stem
        t = pd.read_csv(f, dtype={"individualID": str, v: str})
        t["key"] = t["dataset"] + "|" + t["individualID"]
        X_parts.append(t[["key", "dataset", "individualID", "protein", "expr_raw_log2"]])
        V[v] = t.drop_duplicates("key").set_index("key")[v]
    long = pd.concat(X_parts).drop_duplicates(["key", "protein"])
    conflict = pd.concat(X_parts).groupby(["key", "protein"]).expr_raw_log2.nunique().gt(1).sum()
    if conflict:
        raise ValueError(f"CSV bridge: {conflict} person-protein values differ between files")
    X = long.pivot(index="key", columns="protein", values="expr_raw_log2")
    ids = long.drop_duplicates("key").set_index("key")[["dataset", "individualID"]]
    panel = [g for g in cfg["panel"] if g in X.columns]
    out = {}
    for cohort, g in ids.groupby("dataset"):
        keys = g.index
        get = lambda v: V[v].reindex(keys) if v in V else pd.Series(np.nan, index=keys)
        cols = cb["cols"]
        clin = pd.DataFrame({
            "braak": pd.to_numeric(get(cols["braak"]), errors="coerce"),
            "cerad": pd.to_numeric(get(cb["cerad_by_cohort"][cohort]), errors="coerce"),
            "sex": get(cols["sex"]).map(lambda s: np.nan if pd.isna(s) else float(str(s).lower() == "male")),
            "pmi": pd.to_numeric(get(cols["pmi"]), errors="coerce"),
            "apoe": _apoe4(get(cols["apoe"])),
        })
        clin.index = g["individualID"].values
        prot = X.loc[keys, panel].astype(float)
        prot.index = g["individualID"].values
        out[cohort] = dict(prot=prot, clin=clin, batch=pd.Series(np.nan, index=prot.index),
                           tissue=pd.Series(np.nan, index=prot.index), inputs=files,
                           dup_choice=pd.DataFrame())
        log(f"[csv:{cohort}] {len(prot)} people x {len(panel)} panel proteins (expr_raw_log2)")
    return out


# --------------------------------------------------------------------------- v1 bridge
def load_v1_bridge(cfg, log=print):
    """The committed 80-protein table -> per-cohort dicts shaped like load_cohort_raw."""
    p = C.path(cfg, "v1_table")
    d = pd.read_csv(p, index_col=0)
    d.index = d.index.astype(str)
    vb = cfg["v1_bridge"]
    panel = [g for g in cfg["panel"] if g in d.columns]
    out = {}
    for cohort, g in d.groupby(vb["cohort_col"]):
        clin = pd.DataFrame(index=g.index)
        for k, col in vb["cols"].items():
            clin[k] = g[col]
        clin["cerad"] = g[vb["cerad_by_cohort"][cohort]]
        out[cohort] = dict(prot=g[panel].astype(float), clin=clin, batch=pd.Series(np.nan, index=g.index),
                           tissue=pd.Series(np.nan, index=g.index), inputs=[p],
                           dup_choice=pd.DataFrame())
        log(f"[v1:{cohort}] {len(g)} people x {len(panel)} panel proteins (expr_z, no age/batch/proteome)")
    return out
