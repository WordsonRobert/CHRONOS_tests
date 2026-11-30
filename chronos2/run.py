"""CHRONOS v2 command line.

  python -m chronos2.run --stage 1 [--source raw|csv|v1]  loading, harmonisation, lockbox, missingness
  python -m chronos2.run --stage 3                        cell-type / latent scores, tier residuals
  python -m chronos2.run --stage 4 --tier T1 [--mnar]     partial correlations, bootstrap, CPSS, meta
  python -m chronos2.run --stage 6 --tier T1              pre-registered stage-dependence tests

Person-level tables go to work/ (git-ignored); aggregate outputs to chronos2_results/.
Lockbox people are invisible to every stage unless --unlock is given (Stage 3 and 6 only).
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import time

import numpy as np
import pandas as pd

from . import adjust, config as C, ggm, guard, harmonise, io, meta, missing, stage_tests
from .provenance import meta_block, read_parquet, write_json, write_parquet


def _log(msg):
    print(msg, flush=True)


def _work(cfg):
    return C.path(cfg, "work")


def _out(cfg):
    return C.path(cfg, "out")


def _tag(unlock):
    return "_unlocked" if unlock else ""


# --------------------------------------------------------------------------- stage 1-2
def stage1(cfg, a):
    if a.source == "raw":
        data = {c: io.load_cohort_raw(cfg, c, _log) for c in cfg["cohorts"]}
    elif a.source == "csv":
        data = io.load_csv_bridge(cfg, _log)
    else:
        data = io.load_v1_bridge(cfg, _log)
    inputs = sorted({str(p) for d in data.values() for p in d["inputs"]})
    persons, prot = harmonise.build_persons(cfg, data, "raw" if a.source == "raw" else "bridge", _log)
    lb = harmonise.draw_lockbox(cfg, persons, _log)
    persons.loc[persons.index.isin(lb["ids"]), "role"] = "lockbox"
    m = meta_block(cfg, inputs, stage=1, source=a.source)
    w = _work(cfg)
    write_parquet(persons, w / "persons.parquet", m)
    for c, X in prot.items():
        write_parquet(X, w / f"prot_{c}.parquet", {**m, "cohort": c,
                                                   "scale": "expr_z" if a.source == "v1" else "log2"})
    mt = missing.missing_table(prot)
    o = _out(cfg)
    write_parquet(mt, o / "stage1_missingness.parquet", m)
    panel = cfg["panel"]
    net = {}
    for c, X in prot.items():
        keep, dropped, absent = missing.network_proteins(X, panel, cfg["missing"]["max_frac_network"])
        net[c] = dict(network=len(keep), excluded_missing=dropped, absent=absent)
        _log(f"  {c}: {len(keep)}/{len(panel)} panel proteins in network; excluded {dropped}; absent {absent}")
    summary = dict(
        counts=persons.groupby(["cohort", "role"]).size().rename("n").reset_index().to_dict("records"),
        braak=persons.groupby(["cohort", "braak"]).size().rename("n").reset_index().to_dict("records"),
        network=net, lockbox_sha256=lb["sha256"], lockbox_n=len(lb["ids"]),
        dup_symbols={c: len(d["dup_choice"]) for c, d in data.items()})
    write_json(summary, o / "stage1_summary.json", m)
    for c, d in data.items():
        if len(d["dup_choice"]):
            write_parquet(d["dup_choice"], o / f"stage1_dup_symbols_{c}.parquet", m)


def load_persons(cfg, unlock):
    persons, pm = read_parquet(_work(cfg) / "persons.parquet")
    lbf = _work(cfg) / "lockbox.json"
    rec = json.loads(lbf.read_text())
    assert harmonise._hash_ids(rec["ids"]) == rec["sha256"], "lockbox file was modified"
    persons = harmonise.apply_lockbox(persons, rec, unlock)
    if not unlock:
        assert not persons.index.isin(rec["ids"]).any()
    return persons, pm, [lbf]


def load_prot(cfg, cohort, persons):
    X, pm = read_parquet(_work(cfg) / f"prot_{cohort}.parquet")
    return X.loc[X.index.intersection(persons.index)], pm


# --------------------------------------------------------------------------- stage 3
def stage3(cfg, a):
    persons, pm, extra = load_persons(cfg, a.unlock)
    panel = cfg["panel"]
    m = meta_block(cfg, [_work(cfg) / "persons.parquet", *extra], stage=3, unlock=a.unlock)
    qc_rows, lat_rows, design_notes = [], [], {}
    for c in sorted(persons.cohort.unique()):
        pc = persons[persons.cohort == c]
        X, xm = load_prot(cfg, c, pc)
        pc = pc.loc[X.index]
        _log(f"[{c}] n={len(X)}, {X.shape[1]} proteins ({xm.get('scale')})")
        adj, rep = adjust.build_adjustment(cfg, c, X, pc, panel, C.seed(cfg, "stage3", c), _log)
        write_parquet(adj, _work(cfg) / f"adj_{c}{_tag(a.unlock)}.parquet", {**m, "cohort": c})
        if rep:
            qc_rows.append(rep["qc"].assign(cohort=c))
            if len(rep["latent"]):
                lat_rows.append(rep["latent"].assign(cohort=c))
            for _, r in rep["qc"].iterrows():
                if r.get("flag_low_corr") or r.get("flag_not_negative") is True:
                    _log(f"  QC FLAG {c} {r.score}: marker corr {r.mean_marker_corr:.2f}, "
                         f"corr with neuron {r.get('corr_with_neuron', np.nan):+.2f}")
        Xp = harmonise.scale_within(X[[p for p in panel if p in X.columns]])
        for tier, tv in cfg["tiers"].items():
            D, names, notes = adjust.tier_design(pc, adj, tv)
            need = [v for v in ("cell", "latent") if v in tv]
            have = {v: any(n.startswith("cell_" if v == "cell" else "PC") for n in names) for v in need}
            if not all(have.values()):
                _log(f"  {tier}: skipped ({', '.join(v for v, h in have.items() if not h)} unavailable)")
                design_notes[f"{c}|{tier}"] = ["skipped"] + notes
                continue
            R = adjust.residualise(Xp, D)
            write_parquet(R, _work(cfg) / f"res_{tier}_{c}{_tag(a.unlock)}.parquet",
                          {**m, "cohort": c, "tier": tier, "q": len(names) - 1, "covariates": names,
                           "notes": notes})
            design_notes[f"{c}|{tier}"] = dict(q=len(names) - 1, covariates=names, notes=notes)
            _log(f"  {tier}: q={len(names) - 1} covariates; notes: {notes or 'none'}")
    o = _out(cfg)
    if qc_rows:
        write_parquet(pd.concat(qc_rows, ignore_index=True), o / "stage3_score_qc.parquet", m)
    if lat_rows:
        write_parquet(pd.concat(lat_rows, ignore_index=True), o / "stage3_latent_factors.parquet", m)
    write_json(design_notes, o / "stage3_designs.json", m)


def load_residuals(cfg, tier, persons, unlock=False):
    out, metas, files = {}, {}, []
    for c in sorted(persons.cohort.unique()):
        f = _work(cfg) / f"res_{tier}_{c}{_tag(unlock)}.parquet"
        if not f.exists():
            continue
        R, rm = read_parquet(f)
        out[c] = R.loc[R.index.intersection(persons.index)]
        metas[c] = rm
        files.append(f)
    if not out:
        sys.exit(f"no {tier} residuals found; run --stage 3 first")
    return out, metas, files


# --------------------------------------------------------------------------- stage 4
def stage4(cfg, a):
    persons, _, extra = load_persons(cfg, unlock=False)
    res, metas, files = load_residuals(cfg, a.tier, persons)
    panel = cfg["panel"]
    per, info = {}, {}
    t0 = time.time()
    for c, R in res.items():
        Xraw, _ = load_prot(cfg, c, persons[persons.cohort == c])
        keep, dropped, _ = missing.network_proteins(Xraw, panel, cfg["missing"]["max_frac_network"])
        q = metas[c]["q"]
        Rk = R[keep]
        rng = np.random.default_rng(C.seed(cfg, "stage4", a.tier, c))
        r = ggm.cohort_ggm(Rk.values, q, cfg, rng, n_boot=a.n_boot)
        r["proteins"] = keep
        if not a.no_cpss:
            cp = cfg["cpss"]
            ci = {}
            r["pi"] = ggm.cpss(Rk.values, cp["q_sel"], cp["n_pairs"] if a.cpss_pairs is None else a.cpss_pairs,
                               rng, cfg["missing"]["min_pair_n"], cp["bisect_iter"], cp["glasso_max_iter"],
                               cp["glasso_tol"], info=ci, log=_log, enet_tol=cp["glasso_enet_tol"],
                               mode=cp["glasso_mode"])
            r["info"]["cpss"] = {k: v for k, v in ci.items() if k != "failures"}
            _log(f"[{c}] CPSS alpha={ci['alpha']:.4g} ({ci['edges_full']} edges on full data, "
                 f"{ci['q_mean']:.1f} per half; {ci['halves_failed']} failed fits)")
        per[c] = r
        info[c] = {**r["info"], "excluded_missing": dropped, "proteins": len(keep)}
        _log(f"[{c}] n={len(Rk)} p={len(keep)} q={q} {r['info']['method']} "
             f"({time.time() - t0:.0f}s)")
    df = meta.edge_table(panel, per, a.tier, cfg["ggm"]["ci"])
    cp = cfg["cpss"]
    npairs = len(df)
    summ = dict(per_cohort=info, n_pairs=npairs,
                fdr_edges=int((df.q_fdr < cfg["fdr"]).sum()),
                mb_bound=ggm.mb_bound(max([i["cpss"]["q_mean"] for i in info.values() if "cpss" in i],
                                          default=cp["q_sel"]), cp["threshold"], npairs),
                stable_edges={c: int((df[f"pi_{c}"] >= cp["threshold"]).sum())
                              for c in per if f"pi_{c}" in df},
                n_boot=a.n_boot if a.n_boot is not None else cfg["ggm"]["n_boot"],
                cpss=not a.no_cpss)
    m = meta_block(cfg, [_work(cfg) / "persons.parquet", *extra, *files], stage=4, tier=a.tier,
                   summary=summ)
    write_parquet(df, _out(cfg) / f"edges_{a.tier}.parquet", m)
    _log(f"edges_{a.tier}: {npairs} pairs; FDR<{cfg['fdr']}: {summ['fdr_edges']}; "
         f"CPSS stable: {summ['stable_edges']}; MB bound E[V] <= {summ['mb_bound']:.2f}")
    if a.mnar:
        mnar(cfg, a, persons, per, metas)


def mnar(cfg, a, persons, per, metas):
    """Five MinProb imputations -> Rubin's rules; flag edges whose sign or significance changes."""
    mc, panel, rows = cfg["missing"], cfg["panel"], []
    for c, r in per.items():
        pc = persons[persons.cohort == c]
        X, _ = load_prot(cfg, c, pc)
        pc = pc.loc[X.index]
        adj = None
        fa = _work(cfg) / f"adj_{c}.parquet"
        if fa.exists():
            adj, _ = read_parquet(fa)
            adj = adj.reindex(pc.index)
        D, _, _ = adjust.tier_design(pc, adj, cfg["tiers"][a.tier])
        Xp = harmonise.scale_within(X[r["proteins"]])
        rng = np.random.default_rng(C.seed(cfg, "mnar", a.tier, c))
        p, q = len(r["proteins"]), metas[c]["q"]
        zs, vs = [], []
        for _ in range(mc["mnar_imputations"]):
            Xi = missing.minprob_impute(Xp, rng, mc["minprob_quantile"], mc["minprob_sd_scale"])
            R = adjust.residualise(Xi, D)
            rho = ggm.partial_corr(ggm.cov_to_corr(np.cov(R.values, rowvar=False)))
            zs.append(np.arctanh(np.clip(rho, -0.999999, 0.999999)))
            vs.append(np.full_like(rho, 1.0 / (len(R) - (p - 2) - q - 3)))
        zbar, V = missing.rubin(zs, vs)
        z0 = np.arctanh(np.clip(r["rho"], -0.999999, 0.999999))
        se0 = r["se_z"]
        iu = np.triu_indices(p, 1)
        sig0 = np.abs(z0 / se0)[iu] > 1.96
        sig1 = np.abs(zbar / np.sqrt(V))[iu] > 1.96
        P = np.array(r["proteins"])
        rows.append(pd.DataFrame({"cohort": c, "protein_a": P[iu[0]], "protein_b": P[iu[1]],
                                  "rho_main": np.tanh(z0[iu]), "rho_mnar": np.tanh(zbar[iu]),
                                  "sign_change": np.sign(z0[iu]) != np.sign(zbar[iu]),
                                  "sig_change": sig0 != sig1}))
    df = pd.concat(rows, ignore_index=True)
    m = meta_block(cfg, [_work(cfg) / "persons.parquet"], stage="4-mnar", tier=a.tier)
    write_parquet(df, _out(cfg) / f"mnar_{a.tier}.parquet", m)
    _log(f"MNAR: {int(df.sign_change.sum())} sign changes, {int(df.sig_change.sum())} significance "
         f"changes of {len(df)} cohort-edges")


# --------------------------------------------------------------------------- stage 6
def stage6(cfg, a):
    st = cfg["stage6"]
    pr, pr_commit = a._prereg                     # set by guard.require_prereg in main()
    confirmatory = True
    # ---- edge families: primary (alpha), secondary (alpha / n_secondary), positive control (reported)
    prim = [tuple(e) for e in ([st["primary"]] if st["primary"] and isinstance(st["primary"][0], str)
                               else (st["primary"] or []))]
    sec = [tuple(e) for e in (st["secondary"] or [])]
    norm_ = lambda es: sorted(tuple(sorted(e)) for e in es)
    if "primary" in pr:
        pp = pr["primary"]
        pp = [pp] if pp and isinstance(pp[0], str) else pp
        if norm_(pp) != norm_(prim) or norm_(pr.get("secondary", [])) != norm_(sec):
            sys.exit("REFUSED: the edges in the pre-registration file differ from stage6.primary/secondary")
    if len(prim) != 1:
        sys.exit("the pre-registration must name exactly 1 primary edge (stage6.primary)")
    if len(prim) > 1 or len(sec) > st["max_secondary"]:
        sys.exit(f"1 primary and at most {st['max_secondary']} secondary edges allowed "
                 f"(got {len(prim)} + {len(sec)})")
    pcn = tuple(st["positive_control"])
    family = {e: "primary" for e in prim}
    family.update({e: "secondary" for e in sec if e not in family})
    family.setdefault(pcn, "positive_control")
    edges = list(family)
    alpha_of = {"primary": st["alpha"], "secondary": st["alpha"] / max(1, len(sec)),
                "positive_control": st["alpha"]}

    persons, _, extra = load_persons(cfg, unlock=a.unlock)
    res, metas, files = load_residuals(cfg, a.tier, persons, a.unlock)
    sfn = lambda role: (lambda e: C.seed(cfg, "stage6", a.tier, f"{e[0]}--{e[1]}", role))
    kw = dict(n_perm=a.n_perm, n_boot=a.n_boot)
    roles = persons.role
    sel = lambda R, *rs: R[roles.reindex(R.index).isin(rs).values]
    design = st.get("design", "pooled")
    if design == "pooled":
        disc = {c: sel(R, "discovery", "replication") for c, R in res.items()}
    else:
        disc = {c: sel(R, "discovery") for c, R in res.items()}
    disc = {c: R for c, R in disc.items() if len(R)}
    _log(f"design={design}; discovery: {[(c, len(R)) for c, R in disc.items()]}; "
         f"{len(prim)} primary + {len(sec)} secondary + positive control")
    T = stage_tests.test_edges(disc, persons, edges, cfg, sfn("discovery"), label="discovery", **kw)

    # per-cohort gamma: replication cohorts (diverse_replication) or every pooled cohort (pooled)
    per_c = disc if design == "pooled" else         {c: R for c, R in ((c, sel(R, "replication")) for c, R in res.items()) if len(R)}
    reps = []
    for c, R in per_c.items():
        _log(f"per-cohort: {c} n={len(R)}")
        reps.append(stage_tests.test_edges({c: R}, persons, edges, cfg, sfn(f"cohort_{c}"),
                                           n_perm=0, n_boot=a.n_boot, label=f"cohort_{c}"))
    RM = stage_tests.replication_meta(reps, T) if reps else pd.DataFrame({"edge": T.edge})
    out = T.merge(RM, on="edge", how="left")
    out.insert(1, "family", [family[(r.protein_a, r.protein_b)] for r in out.itertuples()])
    out["alpha"] = out.family.map(alpha_of)
    out["pass_discovery"] = out.p_perm <= out.alpha
    # cross-cohort agreement: how many cohorts share the pooled sign (reported, not a gate)
    sg = np.sign(out.set_index("edge").gamma)
    agree = pd.DataFrame({t.set.iloc[0]: np.sign(t.set_index("edge").gamma).reindex(sg.index) == sg
                          for t in reps}) if reps else pd.DataFrame(index=sg.index)
    out["cohorts_same_sign"] = out.edge.map(agree.sum(axis=1)).astype("Int64")
    out["n_cohorts"] = len(reps)
    if design == "diverse_replication":
        out["pass_replication"] = (out.p_one_sided_rep < 0.05) & (np.sign(out.gamma_rep) == np.sign(out.gamma))
    if a.unlock:                                  # descriptive only: gamma + bootstrap CI, no test
        lbx = {c: R for c, R in ((c, sel(R, "lockbox")) for c, R in res.items()) if len(R)}
        L = stage_tests.test_edges(lbx, persons, edges, cfg, sfn("lockbox"), n_perm=0,
                                   n_boot=a.n_boot, label="lockbox")
        L = L[["edge", "n", "gamma", "ci_lo", "ci_hi"]].rename(
            columns={"n": "n_lockbox", "gamma": "gamma_lockbox", "ci_lo": "lockbox_lo", "ci_hi": "lockbox_hi"})
        out = out.merge(L, on="edge", how="left")
    reps_all = pd.concat(reps, ignore_index=True) if reps else pd.DataFrame()
    m = meta_block(cfg, [_work(cfg) / "persons.parquet", *extra, *files], stage=6, tier=a.tier,
                   design=design, confirmatory=confirmatory, unlock=a.unlock, prereg_commit=pr_commit,
                   alpha={k: float(v) for k, v in alpha_of.items()}, n_perm=a.n_perm or st["n_perm"])
    lab = "confirmatory" if confirmatory else "exploratory"
    write_parquet(out, _out(cfg) / f"stage6_{a.tier}_{lab}.parquet", m)
    if len(reps_all):
        write_parquet(reps_all, _out(cfg) / f"stage6_{a.tier}_{lab}_by_cohort.parquet", m)
    cols = [c for c in ["edge", "family", "n", "gamma", "p_perm", "alpha", "pass_discovery", "ci_lo",
                        "ci_hi", "bounded", "cohorts_same_sign", "I2_rep", "pass_replication",
                        "gamma_lockbox", "lockbox_lo", "lockbox_hi"] if c in out]
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        _log(out[cols].round(4).to_string(index=False))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="chronos2.run")
    ap.add_argument("--stage", type=int, required=True, choices=[1, 3, 4, 6])
    ap.add_argument("--config", default=str(C.DEFAULT))
    ap.add_argument("--source", choices=["raw", "csv", "v1"], default="raw")
    ap.add_argument("--tier", default="T1")
    ap.add_argument("--unlock", action="store_true", help="include lockbox people (stage 3 / 6)")
    ap.add_argument("--prereg", default=None,
                    help="config hash registered in the committed prereg file (required for stage 6)")
    ap.add_argument("--n-boot", type=int, default=None)
    ap.add_argument("--n-perm", type=int, default=None)
    ap.add_argument("--no-cpss", action="store_true")
    ap.add_argument("--cpss-pairs", type=int, default=None)
    ap.add_argument("--mnar", action="store_true")
    a = ap.parse_args(argv)
    cfg = C.load(a.config)
    if a.unlock and a.stage not in (3, 6):
        sys.exit("--unlock is only allowed for stages 3 and 6")
    _log(f"chronos2 stage {a.stage} | config {cfg['_sha256'][:12]}")
    if a.stage in guard.GUARDED:                  # real cohort data only ever reaches this module
        a._prereg = guard.require_prereg(cfg, a.prereg, guard.GUARDED[a.stage])
        _log(f"pre-registration {C.path(cfg, 'prereg').name} at commit {a._prereg[1][:10]} matches; "
             f"an explicit go-ahead from Gautam or Wordson is also required (not checkable here)")
    {1: stage1, 3: stage3, 4: stage4, 6: stage6}[a.stage](cfg, a)


if __name__ == "__main__":
    main()
