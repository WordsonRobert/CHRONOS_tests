"""Stage 6: does a pre-registered edge change with Braak?

Per edge i-j, within cohort, from the tier residuals:
  1. e_i, e_j = residuals of x_i, x_j on the other panel proteins (as Stage 4 conditions), standardised.
     Missing predictor values are filled by their Gaussian conditional mean given the person's
     observed proteins (cohort covariance); outcomes are never imputed.
  2. pooled model  e_j = a_c + b_c e_i + gamma (e_i * s) + delta s + eps,  s = Braak centred within cohort.
  3. symmetric statistic: mean of the gamma t statistics for (j on i) and (i on j).
  4. permutation: Braak permuted within cohort x APOE4 strata (never across cohorts), the same
     permuted s for both directions (see permutation_test for why not Freedman-Lane).
  5. TOST: bounded if the bootstrap (within-cohort) CI of gamma sits inside +-delta.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from .meta import meta_dl
from .missing import pairwise_cov


# --------------------------------------------------------------------------- conditioning
def conditional_fill(A, C):
    """Fill NaNs row-wise by E[x_mis | x_obs] under N(0, C). A is centred residuals."""
    A = np.array(A, float, copy=True)
    miss = ~np.isfinite(A)
    if not miss.any():
        return A
    pats, inv = np.unique(miss, axis=0, return_inverse=True)
    for k, m in enumerate(pats):
        if not m.any():
            continue
        rows = np.where(inv.ravel() == k)[0]
        o = ~m
        if not o.any():
            A[np.ix_(rows, m)] = 0.0
            continue
        W = np.linalg.solve(C[np.ix_(o, o)], C[np.ix_(o, m)])
        A[np.ix_(rows, m)] = A[np.ix_(rows, o)] @ W
    return A


def condition_pair(R, i, j, min_pair_n=30):
    """R: person x protein residuals of ONE cohort (array, NaN kept). -> standardised e_i, e_j."""
    A = np.asarray(R, float)
    A = A - np.nanmean(A, 0)
    C, _, _ = pairwise_cov(A, min_pair_n)
    rest = [k for k in range(A.shape[1]) if k not in (i, j)]
    F = conditional_fill(A[:, rest], C[np.ix_(rest, rest)])
    D = np.column_stack([np.ones(len(A)), F])
    out = []
    for t in (i, j):
        y = A[:, t]
        ok = np.isfinite(y)
        e = np.full(len(y), np.nan)
        coef, *_ = np.linalg.lstsq(D[ok], y[ok], rcond=None)
        r = y[ok] - D[ok] @ coef
        e[ok] = (r - r.mean()) / r.std(ddof=1)
        out.append(e)
    return out


# --------------------------------------------------------------------------- model
def _designs(ei, s, D):
    full = np.column_stack([D, D * ei[:, None], ei * s, s])
    red = np.column_stack([D, D * ei[:, None], s])
    return full, red, 2 * D.shape[1]          # index of ei*s in the full design


def _t_many(X, Y, k):
    XtXi = np.linalg.pinv(X.T @ X)
    B = XtXi @ X.T @ Y
    Res = Y - X @ B
    df = X.shape[0] - np.linalg.matrix_rank(X)
    s2 = (Res ** 2).sum(0) / df
    return B[k] / np.sqrt(s2 * XtXi[k, k]), B[k]


def interaction_t(ei, ej, s, cohort):
    """t and gamma for ei:s in ej ~ cohort + cohort:ei + ei:s + s."""
    D = pd.get_dummies(pd.Series(cohort), drop_first=False).astype(float).values
    X, _, k = _designs(ei, s, D)
    t, g = _t_many(X, ej[:, None], k)
    return float(t[0]), float(g[0])


def strata_perms(strata, n_perm, rng):
    """(n_perm, n) index arrays; each row permutes people only within their stratum."""
    strata = np.asarray(strata)
    n = len(strata)
    P = np.tile(np.arange(n), (n_perm, 1))
    for g in np.unique(strata):
        I = np.where(strata == g)[0]
        if len(I) > 1:
            P[:, I] = rng.permuted(np.tile(I, (n_perm, 1)), axis=1)
    return P


def _t_batch(D, a, b, S):
    """gamma t for b ~ D + D*a + a*s + s, for every column s of S (n x m), batched."""
    n, m = S.shape
    base = np.column_stack([D, D * a[:, None]])                 # n x 2C, fixed
    X = np.concatenate([np.broadcast_to(base, (m,) + base.shape),
                        (a[:, None] * S).T[:, :, None], S.T[:, :, None]], axis=2)   # m x n x K
    k = base.shape[1]
    XtX = np.einsum("mnk,mnl->mkl", X, X)
    Xty = np.einsum("mnk,n->mk", X, b)
    B = np.linalg.solve(XtX, Xty[..., None])[..., 0]
    res = b[None, :] - np.einsum("mnk,mk->mn", X, B)
    s2 = (res ** 2).sum(1) / (n - X.shape[2])
    ek = np.zeros((m, X.shape[2], 1)); ek[:, k] = 1
    ikk = np.linalg.solve(XtX, ek)[:, k, 0]
    return B[:, k] / np.sqrt(s2 * ikk)


def permutation_test(ei, ej, s, cohort, strata, n_perm, rng, chunk=500):
    """Symmetric test: t = mean of the gamma t for (j on i) and (i on j).
    Null: Braak permuted within cohort x APOE4 strata (never across cohorts), the SAME permuted s
    used for both directions. (Freedman-Lane residual permutation was tried and rejected: each
    direction permutes its own residuals, so the averaged null t is too narrow - FPR 0.16 at 0.05.)
    The stage main effect is removed from e_i, e_j within cohort beforehand (edge_data)."""
    D = pd.get_dummies(pd.Series(cohort), drop_first=False).astype(float).values
    t1, g1 = interaction_t(ei, ej, s, cohort)
    t2, g2 = interaction_t(ej, ei, s, cohort)
    t_obs = (t1 + t2) / 2
    exceed, done = 0, 0
    while done < n_perm:
        m = min(chunk, n_perm - done)
        S = s[strata_perms(strata, m, rng)].T                    # n x m
        tt = (_t_batch(D, ei, ej, S) + _t_batch(D, ej, ei, S)) / 2
        exceed += int((np.abs(tt) >= abs(t_obs) - 1e-12).sum())
        done += m
    return float(t_obs), float((g1 + g2) / 2), (1 + exceed) / (1 + n_perm)


def boot_gamma(ei, ej, s, cohort, n_boot, rng):
    """Within-cohort person bootstrap of the symmetric gamma."""
    cohort = np.asarray(cohort)
    groups = [np.where(cohort == c)[0] for c in np.unique(cohort)]
    out = np.empty(n_boot)
    for b in range(n_boot):
        idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
        g1 = interaction_t(ei[idx], ej[idx], s[idx], cohort[idx])[1]
        g2 = interaction_t(ej[idx], ei[idx], s[idx], cohort[idx])[1]
        out[b] = (g1 + g2) / 2
    return out


# --------------------------------------------------------------------------- driver
def edge_data(res_by_cohort, persons, edge, braak_range, min_pair_n=30):
    """Stack e_i, e_j, s, cohort, apoe4 over cohorts for one edge (rows with both e's)."""
    a, b = edge
    rows = []
    for c, R in res_by_cohort.items():
        if a not in R.columns or b not in R.columns:
            continue
        pc = persons.loc[R.index]
        keep = pc.braak.between(*braak_range)
        Rk = R[keep]
        if len(Rk) < 30:
            continue
        ei, ej = condition_pair(Rk.values, Rk.columns.get_loc(a), Rk.columns.get_loc(b), min_pair_n)
        s = pc.braak[keep].astype(float).values
        ok = np.isfinite(ei) & np.isfinite(ej)
        s = s - s[ok].mean()
        S1 = np.column_stack([np.ones(ok.sum()), s[ok]])
        for e in (ei, ej):                       # remove the linear stage main effect
            coef, *_ = np.linalg.lstsq(S1, e[ok], rcond=None)
            e[ok] = e[ok] - S1 @ coef
        ap = pc.apoe4[keep].astype(float).fillna(-1).astype(int).astype(str).values
        rows.append(pd.DataFrame({"ei": ei[ok], "ej": ej[ok], "s": s[ok], "cohort": c,
                                  "apoe4": ap[ok]}))
    return pd.concat(rows, ignore_index=True) if rows else None


def test_edges(res_by_cohort, persons, edges, cfg, seed_fn, n_perm=None, n_boot=None, label=""):
    st = cfg["stage6"]
    n_perm = st["n_perm"] if n_perm is None else n_perm
    n_boot = st["n_boot"] if n_boot is None else n_boot
    delta, ci = st["tost_delta"], st["tost_ci"]
    out = []
    for e in edges:
        d = edge_data(res_by_cohort, persons, e, st["braak_range"], cfg["missing"]["min_pair_n"])
        row = dict(edge=f"{e[0]}--{e[1]}", protein_a=e[0], protein_b=e[1], set=label)
        if d is None:
            out.append({**row, "status": "no data"})
            continue
        strata = d[[k for k in st["perm_strata"] if k in d]].map(str).agg("|".join, axis=1).values
        rng = np.random.default_rng(seed_fn(e))
        t, g, p = permutation_test(d.ei.values, d.ej.values, d.s.values, d.cohort.values, strata, n_perm, rng)
        bg = boot_gamma(d.ei.values, d.ej.values, d.s.values, d.cohort.values, n_boot, rng) if n_boot else None
        a = (1 - ci) / 2
        lo, hi = (np.quantile(bg, [a, 1 - a]) if bg is not None else (np.nan, np.nan))
        out.append({**row, "status": "ok", "n": len(d),
                    **{f"n_{c}": int((d.cohort == c).sum()) for c in d.cohort.unique()},
                    "gamma": g, "t": t, "p_perm": p,
                    "gamma_se_boot": float(bg.std(ddof=1)) if bg is not None else np.nan,
                    "ci_lo": lo, "ci_hi": hi, "tost_delta": delta,
                    "bounded": bool(lo > -delta and hi < delta)})
    return pd.DataFrame(out)


def replication_meta(rep_tables, disc):
    """Meta-analyse gamma over replication cohorts (each tested separately); one-sided p in the
    discovery direction."""
    rows = []
    for e, dr in disc.set_index("edge").iterrows():
        g = np.array([t.set_index("edge").loc[e, "gamma"] if e in set(t.edge) else np.nan
                      for t in rep_tables])
        se = np.array([t.set_index("edge").loc[e, "gamma_se_boot"] if e in set(t.edge) else np.nan
                       for t in rep_tables])
        gm, sem, I2, Q, _ = meta_dl(g, se)
        sign = np.sign(dr.get("gamma", np.nan))
        p1 = norm.sf(sign * gm / sem) if np.isfinite(gm) and sem > 0 else np.nan
        rows.append(dict(edge=e, gamma_rep=gm, se_rep=sem, I2_rep=I2, p_one_sided_rep=p1))
    return pd.DataFrame(rows)
