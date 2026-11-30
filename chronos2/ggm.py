"""Stage 4 (per cohort): exact partial correlations, Fisher-z SEs, person bootstrap, CPSS.

At p = 80 every cohort has n - q >= 2p, so the pairwise-complete covariance is inverted directly.
Ledoit-Wolf shrinkage (the DAG1 StateSystem.fit estimator) is used only below that, and flagged.
No arrow directions are produced: they are not identified for a linear-Gaussian model.
"""
import warnings

import numpy as np
from sklearn.covariance import graphical_lasso, ledoit_wolf_shrinkage

from .missing import pairwise_cov


def partial_corr(C):
    Th = np.linalg.inv(C)
    d = np.sqrt(np.diag(Th))
    R = -Th / np.outer(d, d)
    np.fill_diagonal(R, 1.0)
    return R


def cov_to_corr(C):
    d = np.sqrt(np.diag(C))
    R = C / np.outer(d, d)
    np.fill_diagonal(R, 1.0)
    return R


def lw_intensity(R):
    """Ledoit-Wolf shrinkage intensity for the correlation scale. Rows with any NaN are dropped;
    if too few remain, gaps are set to 0 (= the column mean of the centred residuals) for the
    intensity estimate only, never for the covariance itself."""
    A = np.asarray(R, float)
    cc = np.isfinite(A).all(1)
    if cc.sum() >= 2 * A.shape[1]:
        B = A[cc]
    else:
        B = np.where(np.isfinite(A), A, 0.0)
    B = (B - B.mean(0)) / B.std(0)
    return float(ledoit_wolf_shrinkage(B, assume_centered=True))


def precision_partial(R, q, ratio=2.0, min_pair_n=30):
    """R: person x protein tier residuals (NaN kept). Returns rho, n_ij, info."""
    n, p = R.shape
    C, N, n_low = pairwise_cov(R, min_pair_n)
    Cr = cov_to_corr(C)
    method = "unshrunk"
    if n - q < ratio * p:
        s = lw_intensity(R)
        Cr = (1 - s) * Cr + s * np.eye(p)
        method = f"ledoit_wolf({s:.3f})"
    return partial_corr(Cr), N, dict(method=method, n=n, p=p, q=q, pairs_below_min_n=n_low)


def fisher_se(N, p, q):
    df = N - (p - 2) - q - 3
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(df > 0, 1.0 / np.sqrt(np.maximum(df, 1)), np.nan)


def bootstrap(R, q, n_boot, rng, ci=0.95, ratio=2.0, min_pair_n=30):
    """Resample people; percentile CI of rho and robust (IQR) SD of Fisher z for every pair."""
    A = np.asarray(R, float)
    n, p = A.shape
    Z = np.empty((n_boot, p, p), dtype=np.float32)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        rho, _, _ = precision_partial(A[idx], q, ratio, min_pair_n)
        Z[b] = np.arctanh(np.clip(rho, -0.999999, 0.999999))
    a = (1 - ci) / 2
    lo, hi = np.tanh(np.quantile(Z, [a, 1 - a], axis=0))
    q25, q75 = np.quantile(Z, [0.25, 0.75], axis=0)
    return lo, hi, (q75 - q25) / 1.349          # robust SD of z: a few degenerate draws can't inflate it


def cohort_ggm(R, q, cfg, rng, n_boot=None):
    g = cfg["ggm"]
    ratio, mpn = g["unshrunk_if_df_ratio"], cfg["missing"]["min_pair_n"]
    rho, N, info = precision_partial(R, q, ratio, mpn)
    p = rho.shape[0]
    se = fisher_se(N, p, q)
    nb = g["n_boot"] if n_boot is None else n_boot
    out = dict(rho=rho, n_ij=N, se_z=se, info=info)
    if nb:
        out["lo"], out["hi"], out["se_z_boot"] = bootstrap(R, q, nb, rng, g["ci"], ratio, mpn)
    return out


# --------------------------------------------------------------------------- CPSS
GLASSO_MAX_ITER, GLASSO_TOL, GLASSO_ENET_TOL, GLASSO_MODE = 200, 1e-3, 1e-6, "cd"
FIT_LOG = []          # one entry per graphical_lasso call: (alpha, mode, convergence warnings, ok)


def _glasso_edges(S, alpha, max_iter=GLASSO_MAX_ITER, tol=GLASSO_TOL, enet_tol=GLASSO_ENET_TOL,
                  mode=GLASSO_MODE):
    """-> (support, |Theta|) over the upper triangle, or (None, reason) if the fit failed or did not
    converge within max_iter (sklearn's ConvergenceWarning is turned into a failure, not ignored).
    Every call is recorded in FIT_LOG with its number of convergence warnings."""
    from sklearn.exceptions import ConvergenceWarning
    p = S.shape[0]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            _, Th = graphical_lasso(S, alpha=alpha, max_iter=max_iter, tol=tol, enet_tol=enet_tol, mode=mode)
        except (FloatingPointError, ValueError) as e:
            FIT_LOG.append((alpha, mode, 0, False))
            return None, f"{type(e).__name__}: {e}"
    nw = sum(issubclass(x.category, ConvergenceWarning) for x in w)
    FIT_LOG.append((alpha, mode, nw, nw == 0))
    if nw:
        return None, f"no convergence in {max_iter} iterations (tol {tol}, enet_tol {enet_tol}, {mode})"
    iu = np.triu_indices(p, 1)
    mag = np.abs(Th[iu])
    return mag > 1e-8, mag


def select_alpha(S, q_target, n_iter=25, max_iter=GLASSO_MAX_ITER, tol=GLASSO_TOL, enet_tol=GLASSO_ENET_TOL,
                 mode=GLASSO_MODE):
    """Bisect the glasso penalty on S (the full data) until ~q_target edges are selected.
    Returns (alpha, n_edges at alpha). Done once per dataset; CPSS reuses alpha on every half."""
    iu = np.triu_indices(S.shape[0], 1)
    srt = np.sort(np.abs(S[iu]))[::-1]
    hi = float(srt[0])
    lo = float(srt[min(4 * q_target, len(srt) - 1)])
    for _ in range(6):                     # widen until the lower end selects >= q_target
        sel, _ = _glasso_edges(S, lo, max_iter, tol, enet_tol, mode)
        if sel is not None and sel.sum() >= q_target:
            break
        lo /= 1.5
    best = (lo, int(sel.sum()) if sel is not None else -1)
    for _ in range(n_iter):
        a = np.sqrt(lo * hi)
        sel, _ = _glasso_edges(S, a, max_iter, tol, enet_tol, mode)
        if sel is None:
            lo = a
            continue
        k = int(sel.sum())
        if abs(k - q_target) < abs(best[1] - q_target):
            best = (a, k)
        if k == q_target:
            break
        lo, hi = (a, hi) if k > q_target else (lo, a)
    return best


def cpss(R, q_sel, n_pairs, rng, min_pair_n=30, n_iter=25, max_iter=GLASSO_MAX_ITER,
         tol=GLASSO_TOL, info=None, log=None, enet_tol=GLASSO_ENET_TOL, mode=GLASSO_MODE):
    """Complementary-pairs stability selection with one penalty: alpha is chosen once on the full
    data (~q_sel edges) and reused on every half-sample, with no bisection inside the loop.
    Half-samples whose glasso fails or does not converge are skipped and logged; pi_hat is the
    selection frequency over the halves that converged. `info` (a dict) receives alpha, the mean
    number of edges per half (the q in the MB bound) and the failures."""
    A = np.asarray(R, float)
    n, p = A.shape
    C, _, _ = pairwise_cov(A, min_pair_n)
    start = len(FIT_LOG)
    alpha, k_full = select_alpha(cov_to_corr(C), q_sel, n_iter, max_iter, tol, enet_tol, mode)
    n_search = len(FIT_LOG) - start
    counts = np.zeros(p * (p - 1) // 2)
    ok, sizes, fails = 0, [], []
    for b in range(n_pairs):
        perm = rng.permutation(n)
        for h, half in enumerate((perm[: n // 2], perm[n // 2: 2 * (n // 2)])):
            Ch, _, _ = pairwise_cov(A[half], min(min_pair_n, len(half) // 2))
            sel, why = _glasso_edges(cov_to_corr(Ch), alpha, max_iter, tol, enet_tol, mode)
            if sel is None:
                fails.append(f"pair {b} half {h}: {why}")
                continue
            counts += sel
            sizes.append(int(sel.sum()))
            ok += 1
    fits = FIT_LOG[start:]
    warned = [f for f in fits if f[2]]
    if log is not None:
        log(f"  CPSS: alpha={alpha:.4g} ({k_full} edges on full data); {len(fits)} glasso fits "
            f"({n_search} alpha search + {len(fits) - n_search} half-samples), "
            f"{len(warned)} with convergence warnings" + (f": {fails[0]}" if fails else ""))
    if info is not None:
        info.update(alpha=alpha, edges_full=k_full, q_mean=float(np.mean(sizes)) if sizes else np.nan,
                    halves_ok=ok, halves_failed=len(fails), failures=fails, fits=len(fits),
                    fits_warned=len(warned), search_fits=n_search)
    return counts / ok if ok else np.full(len(counts), np.nan)


def mb_bound(q_sel, threshold, n_pairs_total):
    """Meinshausen-Buhlmann bound on expected false selections (threshold > 0.5)."""
    return q_sel ** 2 / ((2 * threshold - 1) * n_pairs_total)
