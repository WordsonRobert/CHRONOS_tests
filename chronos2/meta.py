"""Stage 4 (across cohorts): DerSimonian-Laird random-effects meta-analysis on Fisher z, BH-FDR,
and the per-edge output table."""
import numpy as np
import pandas as pd
from scipy.stats import norm


def meta_dl(z, se):
    """z, se: arrays over cohorts for one edge -> (pooled z, se, I^2, Q, tau^2).
    Cohorts with NaN are skipped; one cohort -> that cohort's estimate, I^2 = 0."""
    z, se = np.asarray(z, float), np.asarray(se, float)
    ok = np.isfinite(z) & np.isfinite(se) & (se > 0)
    z, se = z[ok], se[ok]
    k = len(z)
    if k == 0:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    w = 1 / se ** 2
    zf = (w * z).sum() / w.sum()
    if k == 1:
        return zf, np.sqrt(1 / w.sum()), 0.0, 0.0, 0.0
    Q = (w * (z - zf) ** 2).sum()
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (se ** 2 + tau2)
    zr = (ws * z).sum() / ws.sum()
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    return zr, np.sqrt(1 / ws.sum()), I2, Q, tau2


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m:
        o = np.argsort(pv)
        r = pv[o] * m / np.arange(1, m + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty(m)
        out[o] = np.clip(r, 0, 1)
        q[ok] = out
    return q


def edge_table(panel, per_cohort, tier, ci=0.95):
    """per_cohort: {cohort: dict(proteins, rho, n_ij, se_z, [lo, hi, se_z_boot], [pi])} on each
    cohort's own protein list. Returns one row per panel pair."""
    P = len(panel)
    iu = np.triu_indices(P, 1)
    df = pd.DataFrame({"protein_a": np.array(panel)[iu[0]], "protein_b": np.array(panel)[iu[1]],
                       "tier": tier})
    cohorts = list(per_cohort)
    Zs, SEs = [], []
    for c in cohorts:
        r = per_cohort[c]
        pos = {g: i for i, g in enumerate(r["proteins"])}
        ia = np.array([pos.get(g, -1) for g in df.protein_a])
        ib = np.array([pos.get(g, -1) for g in df.protein_b])
        ok = (ia >= 0) & (ib >= 0)

        def take(M):
            v = np.full(len(df), np.nan)
            v[ok] = np.asarray(M)[ia[ok], ib[ok]]
            return v

        rho = take(r["rho"])
        df[f"rho_{c}"] = rho
        df[f"n_{c}"] = take(r["n_ij"])
        se_a = take(r["se_z"])
        if "lo" in r:
            df[f"lo_{c}"], df[f"hi_{c}"] = take(r["lo"]), take(r["hi"])
            se_b = take(r["se_z_boot"])
            df[f"se_z_boot_{c}"] = se_b
            se = np.fmax(se_a, se_b)          # analytic SE is optimistic under missingness/tails
        else:
            se = se_a
        df[f"se_z_{c}"] = se_a
        if "pi" in r:
            pi = np.full(len(df), np.nan)
            pi_m = np.zeros((len(r["proteins"]),) * 2)
            k = len(r["proteins"])
            pi_m[np.triu_indices(k, 1)] = r["pi"]
            pi_m = pi_m + pi_m.T
            pi[ok] = pi_m[ia[ok], ib[ok]]
            df[f"pi_{c}"] = pi
        Zs.append(np.arctanh(np.clip(rho, -0.999999, 0.999999)))
        SEs.append(se)
    Zs, SEs = np.array(Zs), np.array(SEs)
    res = np.array([meta_dl(Zs[:, e], SEs[:, e]) for e in range(len(df))])
    zr, ser, I2, Q, tau2 = res.T
    zc = norm.ppf(0.5 + ci / 2)
    df["rho_pooled"] = np.tanh(zr)
    df["lo_pooled"], df["hi_pooled"] = np.tanh(zr - zc * ser), np.tanh(zr + zc * ser)
    df["p_pooled"] = 2 * norm.sf(np.abs(zr / ser))
    df["q_fdr"] = bh(df["p_pooled"].values)
    df["I2"], df["Q"], df["tau2"] = I2, Q, tau2
    df["k_cohorts"] = np.isfinite(Zs).sum(0)
    pis = [f"pi_{c}" for c in cohorts if f"pi_{c}" in df]
    if pis:
        df["pi_mean"] = df[pis].mean(axis=1)
        df["pi_min"] = df[pis].min(axis=1)
    return df
