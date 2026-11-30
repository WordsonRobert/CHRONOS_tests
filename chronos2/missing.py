"""Missingness: per-cohort filter, pairwise-complete covariance, MNAR (MinProb) sensitivity.

Missing protein values are never filled with 0. The network uses the pairwise-complete
covariance projected to the nearest PD matrix; n_ij is kept for the Stage 4 standard errors.
"""
import numpy as np
import pandas as pd


def missing_table(prot):
    """{cohort: person x protein} -> long table cohort, protein, frac_missing."""
    rows = [pd.DataFrame({"cohort": c, "protein": X.columns, "frac_missing": X.isna().mean().values})
            for c, X in prot.items()]
    return pd.concat(rows, ignore_index=True)


def network_proteins(X, panel, max_frac):
    present = [p for p in panel if p in X.columns]
    frac = X[present].isna().mean()
    keep = [p for p in present if frac[p] <= max_frac]
    dropped = {p: round(float(frac[p]), 3) for p in present if frac[p] > max_frac}
    absent = [p for p in panel if p not in X.columns]
    return keep, dropped, absent


def pairwise_cov(X, min_periods=30, floor=1e-2, return_shrink=False):
    """X: person x protein (DataFrame or array), NaN kept.
    Returns (C_pd, n_ij, n_low) with C_pd the pairwise-complete covariance (each pair centred on
    the people who have both), made positive definite. Pairs observed in fewer than min_periods
    people are set to 0 covariance and counted in n_low.

    PD repair: if the smallest eigenvalue is below floor x mean eigenvalue, the matrix is shrunk
    toward its own diagonal by the smallest weight s that lifts it to that floor. (Clipping
    eigenvalues at 1e-6 x max, as first specified, left bootstrap draws near-singular, with partial
    correlations of +-1.) Well-conditioned matrices are returned unchanged (s = 0)."""
    A = np.asarray(X, dtype=float)
    M = np.isfinite(A).astype(float)
    A0 = np.where(M > 0, A, 0.0)
    N = M.T @ M
    S1 = A0.T @ M                          # S1[i, j] = sum of x_i over people with i and j
    SXY = A0.T @ A0
    with np.errstate(invalid="ignore", divide="ignore"):
        Cv = (SXY - S1 * S1.T / N) / (N - 1)
    low = N < min_periods
    np.fill_diagonal(low, False)
    Cv[low | ~np.isfinite(Cv)] = 0.0
    Cv = (Cv + Cv.T) / 2
    target = floor * np.trace(Cv) / len(Cv)
    s = 0.0
    if np.linalg.eigvalsh(Cv)[0] < target:
        Dg = np.diag(np.diag(Cv))
        lo, hi = 0.0, 1.0
        for _ in range(30):
            mid = (lo + hi) / 2
            if np.linalg.eigvalsh((1 - mid) * Cv + mid * Dg)[0] >= target:
                hi = mid
            else:
                lo = mid
        s = hi
        Cv = (1 - s) * Cv + s * Dg
    out = (Cv, N.astype(int), int(np.triu(low, 1).sum()))
    return out + (s,) if return_shrink else out


def minprob_impute(X, rng, q=0.01, sd_scale=0.3):
    """Left-censored draw per protein from N(q-th percentile, sd_scale * SD), as MinProb."""
    A = np.array(X, dtype=float, copy=True)
    for j in range(A.shape[1]):
        col = A[:, j]
        miss = ~np.isfinite(col)
        if miss.any() and (~miss).sum() > 2:
            obs = col[~miss]
            col[miss] = rng.normal(np.quantile(obs, q), sd_scale * obs.std(ddof=1), miss.sum())
    return pd.DataFrame(A, index=X.index, columns=X.columns) if isinstance(X, pd.DataFrame) else A


def rubin(est, var):
    """est, var: (m, ...) arrays from m imputations -> pooled estimate, total variance."""
    est, var = np.asarray(est), np.asarray(var)
    m = est.shape[0]
    qbar = est.mean(0)
    W = var.mean(0)
    B = est.var(0, ddof=1) if m > 1 else np.zeros_like(qbar)
    return qbar, W + (1 + 1 / m) * B
