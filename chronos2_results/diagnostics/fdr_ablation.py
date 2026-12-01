"""Stage 4 FDR ablation: which generator component makes BH-FDR edge selection overshoot?
Null Stage 6 (d_rho 0), no latent factors. Each condition switches parts of the generator off.
Reports mean FDP, mean selected, and where the false positives sit (touching a decoy protein or not)."""
import os
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
import copy, sys, time
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import norm

sys.path.insert(0, r"C:\neurohertz_experiments_repo\CHRONOS_tests")
from chronos2 import config as C, ggm, meta, simulate as S

REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 20
CONDS = {                 # decoy loading, real-marginal copula, real missingness
    "full":            dict(decoy=True,  copula=True,  miss=True),
    "no_decoy":        dict(decoy=False, copula=True,  miss=True),
    "no_copula":       dict(decoy=True,  copula=False, miss=True),
    "no_missing":      dict(decoy=True,  copula=True,  miss=False),
    "gaussian_only":   dict(decoy=False, copula=False, miss=False),
    "no_decoy_no_cop": dict(decoy=False, copula=False, miss=True),
}
_W = {}


def init():
    cfg = C.load()
    _W["cfg"], _W["w"] = cfg, S.World(cfg, seed=cfg["seed"])


def world_for(cond):
    w = copy.copy(_W["w"])
    w.cohorts = {c: dict(v) for c, v in w.cohorts.items()}
    gq = norm.ppf((np.arange(20000) + 0.5) / 20000)
    for c, v in w.cohorts.items():
        if not cond["copula"]:
            v["marg"] = [gq] * len(w.panel)
        if not cond["miss"]:
            v["mask"] = np.zeros_like(v["mask"])
    return w


def job(args):
    name, n_mult, rep = args
    cfg, cond = _W["cfg"], CONDS[name]
    w = world_for(cond)
    rng = np.random.default_rng(C.seed(cfg, "fdrabl", n_mult, rep))     # same draws across conditions
    E = w.pick_edges(8, rng)
    decoy = w.decoy.copy()
    if not cond["decoy"]:
        w.decoy = np.array([], int)
    dp = dict(id="abl", d_rho=0.0, n_mult=n_mult, latent=0.0, k_diff=8)
    res, persons, uobs, _ = S.generate(w, dp, E, rng)
    P, p = w.panel, len(w.panel)
    iu = np.triu_indices(p, 1)
    truth = w.support[iu]
    dmask = np.isin(iu[0], decoy) | np.isin(iu[1], decoy)
    out = []
    for tier in ("T0", "T1"):
        R = S._tier(res, uobs, tier)
        q = 0 if tier == "T0" else 1
        per = {}
        for c, Rc in R.items():
            rho, N, _ = ggm.precision_partial(Rc.values, q)
            per[c] = dict(proteins=P, rho=rho, n_ij=N, se_z=ggm.fisher_se(N, p, q))
        et = meta.edge_table(P, per, tier)
        sel = et.q_fdr.values < cfg["fdr"]
        fp = sel & ~truth
        # calibration on true non-edges: share of p < 0.05 (should be 0.05)
        pn = et.p_pooled.values[~truth]
        out.append(dict(cond=name, n_mult=n_mult, rep=rep, tier=tier, selected=int(sel.sum()),
                        fp=int(fp.sum()), fdp=fp.sum() / max(sel.sum(), 1),
                        fp_decoy=int((fp & dmask).sum()), fp_other=int((fp & ~dmask).sum()),
                        null_p05=float(np.mean(pn < 0.05)),
                        null_p05_nodecoy=float(np.mean(et.p_pooled.values[~truth & ~dmask] < 0.05))))
    return out


if __name__ == "__main__":
    jobs = [(c, m, r) for c in CONDS for m in (1.0, 2.0) for r in range(REPS)]
    t0 = time.time()
    with ProcessPoolExecutor(10, initializer=init) as ex:
        rows = [x for r in ex.map(job, jobs) for x in r]
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(os.path.dirname(__file__), "fdr_ablation.csv"), index=False)
    pd.set_option("display.width", 200)
    g = df.groupby(["cond", "tier", "n_mult"]).agg(
        fdp=("fdp", "mean"), selected=("selected", "mean"), fp=("fp", "mean"), fp_decoy=("fp_decoy", "mean"),
        fp_other=("fp_other", "mean"), null_p05=("null_p05", "mean"),
        null_p05_nodecoy=("null_p05_nodecoy", "mean")).round(3)
    print(g.reindex(list(CONDS), level=0).to_string())
    print(f"{len(jobs)} datasets, {time.time() - t0:.0f}s")
