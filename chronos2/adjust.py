"""Stage 3: cell-type, myelin and latent-factor scores -> tier covariates -> tier residuals.

Scores are built from proteins OUTSIDE the panel, so panel edges are never regressed out of
themselves. Pathology and cognition (Thal, MMSE, Reagan, ...) are never covariates.
Braak and cerad_h are regressed out of the rest-of-proteome before PCA (pre-registered), so the
latent factors cannot absorb the stage signal that Stage 6 tests.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .harmonise import scale_within

CELL_TYPES = ("neuron", "astrocyte", "microglia", "oligodendrocyte", "endothelial", "myelin")


# --------------------------------------------------------------------------- cell scores
def cell_scores(rest_z, markers, min_markers=2):
    """rest_z: person x protein, within-cohort scaled. Score = mean z of the markers present."""
    out, info = {}, []
    for ct, genes in markers.items():
        g = [x for x in genes if x in rest_z.columns]
        if len(g) >= min_markers:
            out[f"cell_{ct}"] = rest_z[g].mean(axis=1, skipna=True)
            info.append(dict(score=f"cell_{ct}", markers=",".join(g), n_markers=len(g),
                             missing=",".join(sorted(set(genes) - set(g)))))
        else:
            info.append(dict(score=f"cell_{ct}", markers=",".join(g), n_markers=len(g),
                             missing=",".join(sorted(set(genes) - set(g))), skipped=True))
    return pd.DataFrame(out, index=rest_z.index), pd.DataFrame(info)


def state_scores(rest_z, genes):
    g = [x for x in genes if x in rest_z.columns]
    return rest_z[g].add_prefix("state_")


def score_qc(rest_z, scores, info, braak, flag=0.3):
    """Mean inter-marker correlation, neuron-vs-glia sign, each score against Braak."""
    rows = []
    for _, r in info.iterrows():
        if r.get("skipped") is True or r["score"] not in scores:
            continue
        g = r["markers"].split(",")
        cm = rest_z[g].corr().values
        mc = cm[np.triu_indices(len(g), 1)].mean() if len(g) > 1 else np.nan
        ok = scores[r["score"]].notna() & braak.notna()
        rb = spearmanr(scores[r["score"]][ok], braak[ok]).statistic if ok.sum() > 10 else np.nan
        rows.append(dict(score=r["score"], mean_marker_corr=mc, flag_low_corr=bool(mc < flag),
                         spearman_braak=rb))
    q = pd.DataFrame(rows)
    if "cell_neuron" in scores:
        for ct in ("astrocyte", "microglia", "oligodendrocyte", "endothelial"):
            c = f"cell_{ct}"
            if c in scores:
                r = scores["cell_neuron"].corr(scores[c])
                q.loc[q.score == c, "corr_with_neuron"] = r
                q.loc[q.score == c, "flag_not_negative"] = bool(r >= 0)
    return q


# --------------------------------------------------------------------------- latent factors
def lowrank_fill(A, rank=10, n_iter=15):
    """Fill the few gaps of a mostly complete, centred matrix by iterated rank-r SVD."""
    A = np.array(A, dtype=float)
    miss = ~np.isfinite(A)
    if not miss.any():
        return A
    F = np.where(miss, 0.0, A)
    r = min(rank, min(A.shape) - 1)
    for _ in range(n_iter):
        U, S, Vt = np.linalg.svd(F, full_matrices=False)
        L = (U[:, :r] * S[:r]) @ Vt[:r]
        F[miss] = L[miss]
    return F


def n_factors(R, n_perm=50, q=0.95, seed=0, k_max=None):
    """Parallel analysis: keep PCs whose eigenvalue beats the q-quantile of column-permuted data."""
    rng = np.random.default_rng(seed)
    Rc = (R - R.mean(0)) / R.std(0)
    ev = np.linalg.svd(Rc, compute_uv=False) ** 2
    null = np.array([np.linalg.svd(np.column_stack([rng.permutation(c) for c in Rc.T]),
                                   compute_uv=False) ** 2 for _ in range(n_perm)])
    thr = np.quantile(null, q, axis=0)
    fail = ev < thr
    k = int(np.argmax(fail)) if fail.any() else len(ev)
    return min(k, k_max) if k_max else k, ev, thr


def _regress_out(A, Z):
    D = np.column_stack([np.ones(len(Z)), Z])
    coef, *_ = np.linalg.lstsq(D, A, rcond=None)
    return A - D @ coef


def latent_factors(rest_z, persons_c, lat, seed, log=print):
    """PCA of the rest-of-proteome (>= min_observed), after regressing out stage. -> scores, report."""
    dense = rest_z.loc[:, rest_z.notna().mean() >= lat["min_observed"]]
    if dense.shape[1] < 50:
        log(f"  latent: only {dense.shape[1]} well-observed proteins outside the panel; no factors")
        return pd.DataFrame(index=rest_z.index), pd.DataFrame()
    A = dense.values - np.nanmean(dense.values, 0)
    A = lowrank_fill(A, lat["impute_rank"])
    Z = persons_c[lat["regress_out"]].astype(float)
    nimp = int(Z.isna().sum().sum())
    Z = Z.fillna(Z.mean()).values
    A = _regress_out(A, Z)
    k, ev, thr = n_factors(A, lat["n_perm"], lat["quantile"], seed, lat["k_max"])
    U, S, _ = np.linalg.svd(A - A.mean(0), full_matrices=False)
    pcs = pd.DataFrame(U[:, :k] * S[:k], index=rest_z.index, columns=[f"PC{i + 1}" for i in range(k)])
    braak = persons_c["braak"].astype(float)
    ve = S ** 2 / (S ** 2).sum()
    rep = pd.DataFrame([dict(factor=c, var_share=ve[i], eigen=ev[i], null_q=thr[i],
                             pearson_braak=pcs[c].corr(braak),
                             spearman_braak=pcs[c].corr(braak, method="spearman"))
                        for i, c in enumerate(pcs.columns)])
    log(f"  latent: {dense.shape[1]} proteins, parallel analysis keeps k={k} "
        f"({100 * ve[:k].sum():.1f}% of variance); stage covariates imputed for {nimp} values")
    return pcs, rep


# --------------------------------------------------------------------------- tiers
def tier_design(persons_c, adj_c, tier_vars):
    """-> (design matrix with intercept, column names, notes). Missing covariates -> cohort mean."""
    cols, names, notes = [np.ones(len(persons_c))], ["intercept"], []
    for v in tier_vars:
        if v == "batch":
            b = persons_c["batch"]
            if b.notna().sum() == 0:
                notes.append("batch: unavailable")
                continue
            levels = sorted(b.dropna().unique())
            for lv in levels[1:]:
                cols.append((b == lv).fillna(False).astype(float).values); names.append(f"batch_{lv}")
            if b.isna().any():
                notes.append(f"batch: {int(b.isna().sum())} missing -> reference level")
        elif v in ("cell", "latent"):
            pre = "cell_" if v == "cell" else "PC"
            sub = adj_c[[c for c in adj_c.columns if c.startswith(pre)]] if adj_c is not None else None
            if sub is None or sub.shape[1] == 0:
                notes.append(f"{v}: unavailable")
                continue
            for c in sub.columns:
                z = sub[c].astype(float)
                if z.isna().any():
                    notes.append(f"{c}: {int(z.isna().sum())} missing -> mean")
                cols.append(z.fillna(z.mean()).values); names.append(c)
        else:
            z = persons_c[v].astype(float)
            if z.notna().sum() < 2 or z.std() < 1e-12:
                notes.append(f"{v}: unavailable or constant")
                continue
            if z.isna().any():
                notes.append(f"{v}: {int(z.isna().sum())} missing -> mean")
            cols.append(z.fillna(z.mean()).values); names.append(v)
    return np.column_stack(cols), names, notes


def residualise(X, D):
    """Least-squares residuals of every column of X on D, using each column's observed rows."""
    A = np.asarray(X, dtype=float)
    R = np.full_like(A, np.nan)
    for j in range(A.shape[1]):
        ok = np.isfinite(A[:, j])
        if ok.sum() > D.shape[1] + 2:
            coef, *_ = np.linalg.lstsq(D[ok], A[ok, j], rcond=None)
            R[ok, j] = A[ok, j] - D[ok] @ coef
    return pd.DataFrame(R, index=X.index, columns=X.columns) if isinstance(X, pd.DataFrame) else R


def build_adjustment(cfg, cohort, X_all, persons_c, panel, seed, log=print):
    """Scores for one cohort from proteins outside the panel. X_all: person x protein log2."""
    rest = X_all.drop(columns=[p for p in panel if p in X_all.columns])
    if rest.shape[1] == 0:
        log(f"  [{cohort}] no proteins outside the panel: cell-type and latent scores unavailable "
            f"(T1/T2 cannot be built)")
        return pd.DataFrame(index=X_all.index), {}
    rest_z = scale_within(rest)
    cs, info = cell_scores(rest_z, cfg["cell_markers"], cfg["min_markers"])
    ss = state_scores(rest_z, cfg["state_markers"])
    qc = score_qc(rest_z, cs, info, persons_c["braak"].astype(float), cfg["marker_corr_flag"])
    pcs, lat_rep = latent_factors(rest_z, persons_c, cfg["latent"], seed, log)
    adj = pd.concat([cs, ss, pcs], axis=1)
    return adj, dict(markers=info, qc=qc, latent=lat_rep)
