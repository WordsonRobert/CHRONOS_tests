"""Minimum detectable change (MDC) from an MDC simulation run (`python -m chronos2.simulate --mdc`).

  python -m chronos2.mdc sim_runs/<run>/

Detection model, per tested edge (planted stage-varying edges and static null edges; decoys reported apart):
    detected ~ s(achieved d_rho) + hub + |baseline rho| + missingness      (logistic, natural cubic spline)
detected = pooled-discovery permutation p <= alpha, for alpha = primary (0.05) and secondary (0.05 / 3).
MDC = smallest achieved d_rho at which predicted power reaches `power` (0.8), with hub fixed at 0 or 1 and
|rho0|, missingness at their medians over planted edges. 95% CI: percentile bootstrap over datasets (whole
datasets resampled). If the curve never reaches the target within the observed range, the MDC is censored
("> max observed") and the share of censored bootstrap draws is reported.
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

from . import config as C
from .provenance import read_parquet

FORMULA = "det ~ cr(dr, df={df}) + hub + arho + miss"


def prepare(df, alpha):
    d = df[df.kind.isin(["changed_hub", "changed_nonhub", "null"])].copy()
    d = d[d.p.notna()]
    d["det"] = (d.p <= alpha).astype(float)
    d["dr"] = d.achieved.astype(float)
    d["hub"] = d.hub.astype(float)
    d["arho"] = d.rho0.abs()
    return d


def fit(d, df_spline):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return smf.glm(FORMULA.format(df=df_spline), d, family=sm.families.Binomial()).fit()


def mdc_from(model, ref, grid, power):
    out = {}
    for hub in (0.0, 1.0):
        X = pd.DataFrame({"dr": grid, "hub": hub, "arho": ref["arho"], "miss": ref["miss"]})
        pw = np.asarray(model.predict(X))
        hit = np.nonzero(pw >= power)[0]
        out[int(hub)] = (float(grid[hit[0]]) if len(hit) else np.inf, pw)
    return out


def analyse(run_dir, n_boot=None, seed=0):
    run_dir = Path(run_dir)
    cfg = C.load(run_dir / "config.yaml")
    mc = cfg["simulate"]["mdc"]
    df, _ = read_parquet(run_dir / "mdc_edges.parquet")
    nb = mc["n_boot"] if n_boot is None else n_boot
    planted = df[df.kind.isin(["changed_hub", "changed_nonhub"])]
    ref = dict(arho=float(planted.rho0.abs().median()),
               miss=float(planted.miss.median()))
    hi = float(df.achieved.max())
    grid = np.round(np.arange(0, hi + 1e-9, 0.0025), 4)
    rng = np.random.default_rng(seed)
    reps = df.rep.unique()
    summary = dict(run=str(run_dir), truth_shrink=float(df.truth_shrink.dropna().iloc[0]),
                   n_datasets=int(len(reps)), rejected=int((df.kind == "rejected").sum()),
                   n_planted=int(len(planted)), n_planted_positive=int((planted.achieved > 0).sum()),
                   achieved_quantiles=planted.achieved.quantile([.1, .25, .5, .75, .9]).round(3).tolist(),
                   nominal_vs_achieved_mean=[float(planted.nominal.mean()), float(planted.achieved.mean())],
                   reference=ref, power=mc["power"], max_observed_achieved=hi, by_alpha={})
    curves = []
    for name, alpha in mc["alpha"].items():
        d = prepare(df, alpha)
        m = fit(d, mc["spline_df"])
        point = mdc_from(m, ref, grid, mc["power"])
        boots = {0: [], 1: []}
        groups = {r: g for r, g in d.groupby("rep")}
        keys = list(groups)
        for _ in range(nb):
            pick = rng.choice(keys, len(keys), replace=True)
            db = pd.concat([groups[k] for k in pick], ignore_index=True)
            try:
                mb = mdc_from(fit(db, mc["spline_df"]), ref, grid, mc["power"])
            except Exception:
                continue
            for h in (0, 1):
                boots[h].append(mb[h][0])
        res = {}
        for h, lab in ((0, "non_hub"), (1, "hub")):
            b = np.array(boots[h])
            fin = b[np.isfinite(b)]
            lo, hi_ = (np.quantile(b, [0.025, 0.975]) if len(b) else (np.nan, np.nan))
            res[lab] = dict(
                mdc=point[h][0] if np.isfinite(point[h][0]) else f"> {hi:.3f} (not reached)",
                ci95=[float(lo) if np.isfinite(lo) else f"> {hi:.3f}",
                      float(hi_) if np.isfinite(hi_) else f"> {hi:.3f}"],
                boot_draws=int(len(b)), boot_censored_share=float(1 - len(fin) / len(b)) if len(b) else np.nan,
                power_at={str(x): float(point[h][1][np.argmin(np.abs(grid - x))])
                          for x in (0.05, 0.1, 0.2, 0.3, 0.4) if x <= hi + 1e-9})
            curves.append(pd.DataFrame({"alpha_name": name, "alpha": alpha, "hub": h, "d_rho": grid,
                                        "power": point[h][1]}))
        # model-free checks
        zero = d[d.dr == 0]
        dec = df[(df.kind == "decoy") & df.p.notna()]
        bins = pd.cut(d.dr, [-1e-9, 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4 + 1e-9])
        emp = d.groupby([bins, "hub"], observed=True).det.agg(["mean", "size"]).round(3)
        res.update(alpha=alpha, fpr_null_and_zero=float(zero.det.mean()), n_zero=int(len(zero)),
                   fpr_decoy=float((dec.p <= alpha).mean()), n_decoy=int(len(dec)),
                   model_coef={k: float(v) for k, v in m.params.items() if not k.startswith("cr(")},
                   empirical_by_bin={f"{b} hub={int(hh)}": [float(r["mean"]), int(r["size"])]
                                     for (b, hh), r in emp.iterrows()})
        summary["by_alpha"][name] = res
    cap, _ = read_parquet(run_dir / "edge_max_d_rho.parquet")
    summary["edge_max_d_rho_quantiles"] = cap.max_d_rho.quantile([.1, .25, .5, .75, .9]).round(3).tolist()
    summary["edge_max_d_rho_share_ge"] = {str(x): float((cap.max_d_rho >= x - 1e-9).mean())
                                         for x in (0.1, 0.2, 0.3, 0.4)}
    pd.concat(curves).to_parquet(run_dir / "mdc_curve.parquet")
    (run_dir / "mdc_summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(prog="chronos2.mdc")
    ap.add_argument("run_dir")
    ap.add_argument("--n-boot", type=int, default=None)
    a = ap.parse_args(argv)
    s = analyse(a.run_dir, a.n_boot)
    json.dump(s, sys.stdout, indent=2, default=str)
    print()


if __name__ == "__main__":
    main()
