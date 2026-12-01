"""Stage 10: plasmode simulation harness (pilot).

Each dataset is generated from the real cohorts, with known static and stage-varying edges:
  1. Truth: the CPSS-stable support from Stage 4 (pi_mean >= threshold), refit as a precision
     matrix Omega on that support only (covariance selection, Hastie-Tibshirani-Friedman 17.3).
  2. Stage effects: K planted edges (half on the top hub, half not) with
     Omega_ij(s) = Omega_ij + Delta (s - 3), Delta set so the partial correlation changes by
     d_rho across Braak 1-5; PD is checked at s = 1..5 and Delta shrunk if needed.
  3. Composition decoy: u(s) falls with stage and its spread grows with stage; it loads on up to
     `simulate.decoy.n` proteins drawn only from proteins that are not an endpoint of any planted
     static or stage-varying edge (hubs included); see config.yaml. A noisy proxy u_obs is the "cell score" adjusted for at T1.
  4. Latent factors: k static factors with random loadings x `latent` strength.
  5. Marginals and missingness: Gaussian copula -> each cohort's real empirical quantiles;
     whole missingness rows copied from real people in the same cohort and Braak stage.
  6. Design: real n, cohort mix, roles and Braak distribution per cohort, x n_mult.
Then Stage 4 (analytic, no bootstrap/CPSS) and Stage 6 run unchanged, and are scored.

  python -m chronos2.simulate --pilot --jobs 10 --reps 30
"""
import os

BLAS_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
for _v in BLAS_VARS:                     # one BLAS thread per worker; set before numpy is imported
    os.environ[_v] = "1"

import argparse
import itertools
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy.stats import norm

from . import adjust, config as C, ggm, harmonise, meta, stage_tests
from .missing import pairwise_cov
from .provenance import meta_block, read_parquet, write_parquet

BRAAK_RANGE = (1, 5)


# --------------------------------------------------------------------------- truth
def covariance_selection(S, support, n_iter=200, tol=1e-8):
    """MLE of Sigma with Sigma^-1 zero off `support` (HTF Algorithm 17.1, no penalty)."""
    p = len(S)
    W = S.copy()
    for _ in range(n_iter):
        W_old = W.copy()
        for j in range(p):
            o = np.r_[0:j, j + 1:p]
            nz = o[support[j, o]]
            beta = np.zeros(p - 1)
            if len(nz):
                idx = np.searchsorted(o, nz)
                beta[idx] = np.linalg.solve(W[np.ix_(nz, nz)], S[nz, j])
            w12 = W[np.ix_(o, o)] @ beta
            W[o, j] = w12
            W[j, o] = w12
        if np.abs(W - W_old).max() < tol:
            break
    return W, np.linalg.inv(W)


def partial_from_precision(Om):
    d = np.sqrt(np.diag(Om))
    R = -Om / np.outer(d, d)
    np.fill_diagonal(R, 1.0)
    return R


class World:
    """Everything a dataset is generated from: truth, real marginals, masks, design."""

    def __init__(self, cfg, tier="T0", truth="fdr", pi_threshold=0.9, seed=0, truth_shrink=None):
        """truth="fdr": support = pooled q_fdr < cfg fdr (pilot default; at T0 the spec's
        truth="cpss" rule, pi_mean >= pi_threshold, leaves only ~5 edges)."""
        persons, _ = read_parquet(C.path(cfg, "work") / "persons.parquet")
        persons = persons[persons.role != "lockbox"]            # the pilot never sees the lockbox
        edges, _ = read_parquet(C.path(cfg, "out") / f"edges_{tier}.parquet")
        self.cfg = cfg
        prot = {}
        for c in sorted(persons.cohort.unique()):
            X, _ = read_parquet(C.path(cfg, "work") / f"prot_{c}.parquet")
            prot[c] = X.loc[X.index.intersection(persons.index)]
        # common protein set: in every cohort's network at the real missingness
        panel = [g for g in cfg["panel"]
                 if all(g in X.columns and X[g].isna().mean() <= cfg["missing"]["max_frac_network"]
                        for X in prot.values())]
        self.panel = panel
        p = len(panel)
        pos = {g: i for i, g in enumerate(panel)}
        keep = (edges.q_fdr < cfg["fdr"]) if truth == "fdr" else (edges.pi_mean >= pi_threshold)
        stable = edges[keep & edges.protein_a.isin(pos) & edges.protein_b.isin(pos)]
        sup = np.eye(p, dtype=bool)
        for a, b in zip(stable.protein_a, stable.protein_b):
            sup[pos[a], pos[b]] = sup[pos[b], pos[a]] = True
        self.support = sup
        # truth fitted on the discovery cohort's scaled residual correlation
        Xd = harmonise.scale_within(prot["Diverse"][panel])
        S, _, _ = pairwise_cov(Xd.values - np.nanmean(Xd.values, 0))
        S = ggm.cov_to_corr(S)
        # sensitivity option: shrink the real correlation toward I before fitting the truth (default 0)
        self.truth_shrink = float(cfg["simulate"]["truth_shrink"] if truth_shrink is None else truth_shrink)
        S = (1 - self.truth_shrink) * S + self.truth_shrink * np.eye(len(S))
        _, Om = covariance_selection(S, sup)
        self.Omega = Om
        self.rho = partial_from_precision(Om)
        # marginal-correlation ceiling per pair: max(simulate.max_marginal_r, base-truth r + base_r_headroom),
        # so a pair already near the ceiling in the real Diverse data can still move a little
        Sg = np.linalg.inv(Om)
        dd = np.sqrt(np.diag(Sg))
        r0 = np.abs(Sg / np.outer(dd, dd))
        sim = cfg["simulate"]
        self.r_ceiling = np.maximum(sim["max_marginal_r"], r0 + sim["base_r_headroom"])
        np.fill_diagonal(self.r_ceiling, 1.0 + 1e-9)
        hi = np.argwhere(np.triu(self.r_ceiling > sim["max_marginal_r"], 1))
        self.r_ceiling_note = [f"{panel[i]}-{panel[j]} base r {r0[i, j]:.3f} -> ceiling {self.r_ceiling[i, j]:.3f}"
                               for i, j in hi]
        self.n_edges = int(np.triu(sup, 1).sum())
        # real marginals, masks, design
        self.cohorts = {}
        for c, X in prot.items():
            pc = persons.loc[X.index]
            Z = harmonise.scale_within(X[panel])
            self.cohorts[c] = dict(
                marg=[np.sort(Z[g].dropna().values) for g in panel],
                mask=Z.isna().values, braak=pc.braak.values.astype(float),
                apoe4=pc.apoe4.values.astype(float), role=pc.role.values)
        deg = np.triu(sup, 1).sum(0) + np.triu(sup, 1).sum(1)
        dc = cfg["simulate"]["decoy"]
        self.hubs = [int(i) for i in np.argsort(-deg, kind="stable")[:dc["n_hubs"]]]
        self.hub = self.hubs[0]                       # hub edges are planted on this protein
        # Decoy rule (config simulate.decoy): never a hub and never an endpoint of a planted
        # stage-varying edge. Static-edge proteins are eligible. Decoys are drawn first (fixed seed);
        # pick_edges then plants stage changes only on edges that avoid them.
        eligible = np.setdiff1d(np.arange(p), self.hubs)
        if len(eligible) < dc["min"]:
            raise RuntimeError(f"only {len(eligible)} eligible decoy proteins; need >= {dc['min']}")
        k = min(dc["n"], len(eligible))
        drng = np.random.default_rng(C.seed(cfg, "decoy", dc["seed"]))
        self.decoy = np.sort(drng.choice(eligible, k, replace=False))
        dset = set(self.decoy.tolist())
        # tested decoy pairs: prefer a pair with a static edge (where a composition trend can fake a
        # stage-varying partial correlation), then one without
        pairs = list(itertools.combinations(self.decoy.tolist(), 2))
        with_e = [e for e in pairs if sup[e]]
        without = [e for e in pairs if not sup[e]]
        self.decoy_pairs = (with_e[:1] + without[:1] + with_e[1:] + without[1:])[:2]
        n_static = int(sum((sup[i].sum() - 1) > 0 for i in self.decoy))
        self.decoy_note = (f"{k} decoys ({len(eligible)} eligible, {dc['n']} wanted; {n_static} have static "
                           f"edges; tested pairs: {['%s-%s (%s)' % (panel[i], panel[j], 'static edge' if sup[i, j] else 'no edge') for i, j in self.decoy_pairs]})")
        assert not dset & set(self.hubs), "decoy is a hub"

    # ---- which edges get planted / tested
    def pick_edges(self, k_diff, rng, hub_frac=None):
        """hub_frac=None: k_diff // 2 hub edges; otherwise each planted edge is a hub edge w.p. hub_frac."""
        iu = np.triu_indices(len(self.panel), 1)
        dset = set(self.decoy.tolist())
        E = [(i, j) for i, j in zip(*iu) if self.support[i, j] and not set((i, j)) & dset]
        hub = [e for e in E if self.hub in e]
        non = [e for e in E if not set(e) & set(self.hubs)]
        rng.shuffle(hub); rng.shuffle(non)
        kh = min(k_diff // 2 if hub_frac is None else int(rng.binomial(k_diff, hub_frac)), len(hub))
        changed = hub[:kh] + non[:k_diff - kh]
        rng.shuffle(changed)       # planting order decides who gets the PD budget; hub edges get no priority
        nulls = non[k_diff - kh:][:4]
        assert not set().union(*map(set, changed)) & dset, "decoy on a planted stage-varying edge"
        return dict(changed=changed, hub=set(hub[:kh]), null=nulls, decoy=list(self.decoy_pairs))


EDGE_KINDS = ("changed_hub", "changed_nonhub", "null", "decoy")


class DatasetRejected(Exception):
    pass


def omega_of_s(world, changed, d_rho, margin=0.25):
    """{s: Omega(s)} for s = 1..5: Omega(s) = Omega + D (s - 3), with the base Omega unchanged (no diagonal
    load). Each planted edge gets D_ij = -f d_rho sqrt(Omega_ii Omega_jj) / 4, so its partial correlation
    changes by exactly f d_rho across Braak 1-5. f = 1 unless that would push the minimum eigenvalue of any
    Omega(s) below margin x the minimum eigenvalue of the base Omega; then f is bisected down for that edge
    (edges are taken in order, greedily). Returns (mats, {edge: achieved d_rho})."""
    Om = world.Omega
    floor = margin * np.linalg.eigvalsh(Om)[0]
    ceil = world.r_ceiling
    D = np.zeros_like(Om)
    achieved = {}

    def marg_ok(M):
        Sg = np.linalg.inv(M)
        d = np.sqrt(np.diag(Sg))
        return (np.abs(Sg / np.outer(d, d)) <= ceil).all()

    def ok(Dt):
        for s in range(1, 6):
            M = Om + Dt * (s - 3)
            if np.linalg.eigvalsh(M)[0] < floor or not marg_ok(M):
                return False
        return True

    for i, j in changed:
        dr = d_rho.get((i, j), 0.0) if isinstance(d_rho, dict) else d_rho
        unit = -dr * np.sqrt(Om[i, i] * Om[j, j]) / 4

        def with_f(f):
            Dt = D.copy()
            Dt[i, j] = Dt[j, i] = f * unit
            return Dt
        f = 1.0
        if dr and not ok(with_f(1.0)):
            lo, hi = 0.0, 1.0
            for _ in range(30):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if ok(with_f(mid)) else (lo, mid)
            f = lo
        D = with_f(f)
        achieved[(i, j)] = f * dr
    mats = {s: Om + D * (s - 3) for s in range(1, 6)}
    for s, M in mats.items():
        if np.linalg.eigvalsh(M)[0] < floor * (1 - 1e-9):
            raise DatasetRejected(f"Omega({s}) below the PD margin")
        if not marg_ok(M):
            raise DatasetRejected(f"population marginal |r| above the ceiling at Braak {s}")
    return mats, achieved


# --------------------------------------------------------------------------- generator
def _stage_map(scen, cohort):
    """{Braak s: index of the Omega(s) used for that stage in this cohort} (scenario hooks)."""
    m = {s: (1 if s <= 3 else 5) if scen == "step" else s for s in range(1, 6)}
    if cohort != "Diverse" and scen == "flip":            # change reversed outside Diverse
        m = {s: m[6 - s] for s in range(1, 6)}
    if cohort != "Diverse" and scen == "diverse_only":    # no change outside Diverse
        m = {s: m[3] for s in range(1, 6)}
    return m


def _u_moments(s):
    """Composition variable u given (clipped) Braak s: mean falls with stage, spread grows with stage."""
    s = np.asarray(s, float)
    return -0.3 * (s - 3), 0.5 + 0.25 * (s - 1)


def stage_probs(braak):
    """Population Braak distribution of a cohort as the generator uses it (NaN -> 3, clipped to 1-5)."""
    s = np.clip(np.nan_to_num(np.asarray(braak, float), nan=3), *BRAAK_RANGE).astype(int)
    return np.array([np.mean(s == k) for k in range(1, 6)])


def proxy_sd_for(pi, reliability):
    """Proxy noise SD giving reliability Var(u) / Var(u_obs) = reliability, with Var(u) the cohort's
    population variance of u (mixture over Braak stages)."""
    m, sd = _u_moments(np.arange(1, 6))
    var_u = float(pi @ (sd ** 2 + m ** 2) - (pi @ m) ** 2)
    return float(np.sqrt(var_u * (1 - reliability) / reliability))


def generate(world, dp, edges, rng):
    """One dataset -> (res {cohort: protein DataFrame}, persons, uobs {cohort: proxy}, achieved,
    model). model holds what truth B needs (population parameters of this dataset) and the
    rest-of-proteome block used to estimate T2 latent factors."""
    p = len(world.panel)
    sim = world.cfg["simulate"]
    scen = dp.get("scen", "base")
    mats, achieved = omega_of_s(world, edges["changed"], dp["d_rho"], sim["pd_margin"])
    Lchol = {s: np.linalg.cholesky(np.linalg.inv(M)) for s, M in mats.items()}
    comp = sim["composition"]
    strong = scen == "decoy_strong"
    dec_w = comp["loading_strong"] if strong else comp["loading"]
    rel = dp.get("reliability")
    k_lat = sim["latent_k"]
    load = rng.normal(0, sim["latent_load_sd"], (k_lat, p)) * dp["latent"]
    M_rest = sim["rest"]["n"]
    A_rest = rng.normal(0, sim["rest"]["load_sd"], (k_lat, M_rest))
    model = dict(mats=mats, scen=scen, load=load, dec_w=dec_w, A_rest=A_rest, k_lat=k_lat,
                 decoy=np.array(world.decoy), pi={}, proxy_sd={}, batch={}, n={}, rest={})
    res, rows, uobs = {}, [], {}
    for c, w in world.cohorts.items():
        n0 = len(w["braak"])
        n = int(dp["n_abs"]) if dp.get("n_abs") else int(round(n0 * dp["n_mult"]))
        pi = stage_probs(w["braak"])
        proxy_sd = (proxy_sd_for(pi, rel) if rel else
                    comp["proxy_sd_strong"] if strong else comp["proxy_sd"])
        pick = rng.integers(0, n0, n)                     # people resampled -> real design
        s_real = w["braak"][pick]
        s_cl = np.clip(np.nan_to_num(s_real, nan=3), *BRAAK_RANGE).astype(int)
        Zg = np.empty((n, p))
        smap = _stage_map(scen, c)
        for s in range(1, 6):
            ix = np.where(s_cl == s)[0]
            Zg[ix] = rng.normal(size=(len(ix), p)) @ Lchol[smap[s]].T
        F = rng.normal(size=(n, k_lat))
        Zg += F @ load
        mu_u, sd_u = _u_moments(s_cl)
        u = mu_u + sd_u * rng.normal(size=n)
        Zg[:, world.decoy] += dec_w * u[:, None]
        if scen == "batch":                               # 6 batches, partly confounded with stage
            z = s_cl + rng.normal(0, 2, n)
            cuts = np.quantile(z, [1/6, 2/6, 3/6, 4/6, 5/6])
            b = np.digitize(z, cuts)
            Bm = rng.normal(0, 0.4, (6, p))
            Zg += Bm[b]
            model["batch"][c] = Bm
        Zg = (Zg - Zg.mean(0)) / Zg.std(0)
        if w["marg"] is None:                             # validation: Gaussian scale, no copula
            X = Zg.copy()
        else:
            U = norm.cdf(Zg)
            X = np.column_stack([np.quantile(m, U[:, j]) for j, m in enumerate(w["marg"])])
        # missingness rows from real people of the same cohort and Braak stage
        mask = np.zeros_like(X, dtype=bool)
        for s in np.unique(s_real[np.isfinite(s_real)]):
            ix = np.where(s_real == s)[0]
            src = np.where(w["braak"] == s)[0]
            mask[ix] = w["mask"][rng.choice(src, len(ix))]
        if scen == "mnar":                                # low values go missing more often
            low = X < np.nanquantile(np.where(mask, np.nan, X), 0.15, axis=0)
            mask |= low & (rng.random(X.shape) < 0.5)
        X[mask] = np.nan
        if scen == "outliers":                            # 1% of observed values -> +/- 4-6 MADs
            hit = ~mask & (rng.random(X.shape) < 0.01)
            X[hit] = rng.choice([-1, 1], hit.sum()) * rng.uniform(4, 6, hit.sum())
        if scen == "braak_noise":                         # 30% of recorded stages off by one
            flip = rng.random(n) < 0.3
            s_real = np.where(flip, np.clip(s_real + rng.choice([-1, 1], n), 0, 6), s_real)
        idx = [f"{c}|sim{i}" for i in range(n)]
        res[c] = pd.DataFrame(X, index=idx, columns=world.panel)
        uobs[c] = pd.Series(u + proxy_sd * rng.normal(size=n), index=idx)
        # rest of the proteome (outside the panel): loads on the same latent factors; T2 estimates them
        model["rest"][c] = F @ A_rest + rng.normal(size=(n, M_rest))
        model["pi"][c], model["proxy_sd"][c], model["n"][c] = pi, proxy_sd, n
        rows.append(pd.DataFrame({"cohort": c, "braak": s_real, "apoe4": w["apoe4"][pick],
                                  "role": w["role"][pick]}, index=idx))
    tol = sim["sample_r_tolerance"]
    for c, X in res.items():                              # reject a dataset with near-collinear proteins
        R = np.abs(X.corr(min_periods=30).values)
        np.fill_diagonal(R, 0)
        over = np.nan_to_num(R) > world.r_ceiling + tol
        if over.any():
            i, j = np.argwhere(over)[0]
            raise DatasetRejected(f"{c}: sample |r| {R[i, j]:.3f} for {world.panel[i]}-{world.panel[j]} > "
                                  f"ceiling {world.r_ceiling[i, j]:.3f} + {tol}")
    return res, pd.concat(rows), uobs, achieved, model


# --------------------------------------------------------------------------- truth B
def _batch_probs(pi, n_grid=20001):
    """P(batch b | Braak s), b = 0..5: z = s + N(0, 2^2), cut at the population sextiles of z."""
    zs = np.linspace(-9, 15, n_grid)
    cdf = sum(pi[k] * norm.cdf((zs - (k + 1)) / 2) for k in range(5))
    cuts = np.interp([1/6, 2/6, 3/6, 4/6, 5/6], cdf, zs)
    edges_ = np.concatenate([[-np.inf], cuts, [np.inf]])
    return np.array([[norm.cdf((edges_[b + 1] - s) / 2) - norm.cdf((edges_[b] - s) / 2)
                      for b in range(6)] for s in range(1, 6)])


_ZGRID = np.linspace(-8.5, 8.5, 6801)           # tabulation grid of the copula maps g_j
_QZ = np.linspace(-9.0, 9.0, 9001)              # integration grid for Hermite coefficients
_QW = norm.pdf(_QZ) * (_QZ[1] - _QZ[0])
_HERM_K = 100


def _hermite_table(K=_HERM_K):
    """Normalised probabilists' Hermite polynomials h_0..h_K on _QZ (E[h_k h_l] = delta_kl)."""
    H = np.empty((K + 1, len(_QZ)))
    H[0], H[1] = 1.0, _QZ
    for k in range(1, K):
        H[k + 1] = (_QZ * H[k] - np.sqrt(k) * H[k - 1]) / np.sqrt(k + 1)
    return H


_HERM = _hermite_table()


def _copula_tables(world, cohort):
    """g_j(z) = Q_j(Phi(z)), the generator's map to cohort c's real marginal, tabulated on _ZGRID (cached)."""
    cache = world.__dict__.setdefault("_gtab", {})
    if cohort not in cache:
        U = norm.cdf(_ZGRID)
        cache[cohort] = np.array([np.quantile(m, U) for m in world.cohorts[cohort]["marg"]])
    return cache[cohort]


def _components(world, model, cohort):
    """The cohort's population as a Gaussian mixture over (z [p], u_obs [1], rest [M]): one component per
    Braak stage (x batch in the batch scenario). -> list of (weight, mean, cov)."""
    p = len(world.panel)
    A = model["A_rest"]
    M = A.shape[1]
    L = model["load"]
    a = np.zeros(p)
    a[model["decoy"]] = 1.0
    w_ = model["dec_w"]
    pi = model["pi"][cohort]
    smap = _stage_map(model["scen"], cohort)
    Bm = model["batch"].get(cohort)
    Pb = _batch_probs(pi) if Bm is not None else None
    dim = p + 1 + M
    Czr = L.T @ A
    Crr = A.T @ A + np.eye(M)
    comps = []
    for k, s in enumerate(range(1, 6)):
        if pi[k] == 0:
            continue
        m, sd = _u_moments(s)
        Cs = np.zeros((dim, dim))
        Cs[:p, :p] = np.linalg.inv(model["mats"][smap[s]]) + L.T @ L + (w_ * sd) ** 2 * np.outer(a, a)
        Cs[:p, p] = Cs[p, :p] = w_ * sd ** 2 * a
        Cs[p, p] = sd ** 2 + model["proxy_sd"][cohort] ** 2
        Cs[:p, p + 1:] = Czr
        Cs[p + 1:, :p] = Czr.T
        Cs[p + 1:, p + 1:] = Crr
        mu = np.concatenate([w_ * m * a, [m], np.zeros(M)])
        if Bm is None:
            comps.append((pi[k], mu, Cs))
        else:
            for b in range(6):
                if Pb[k, b] > 1e-12:
                    mb = mu.copy()
                    mb[:p] += Bm[b]
                    comps.append((pi[k] * Pb[k, b], mb, Cs))
    return comps


def _mixture_moments(comps):
    mbar = sum(w * mu for w, mu, _ in comps)
    E2 = sum(w * (C + np.outer(mu, mu)) for w, mu, C in comps)
    return mbar, E2 - np.outer(mbar, mbar)


def copula_cov(world, cohort, comps, p):
    """Covariance after the copula step. The generator standardises z with the cohort mean and SD and maps
    z_j -> g_j(z_j) = Q_j(Phi(z_j)). Each mixture component is exactly Gaussian: with z_i = a_i + s_i X_i,
    E[g_i g_j] = sum_k b_ik b_jk R_ij^k (Mehler's expansion), b_ik = E[g_i(a_i + s_i X) h_k(X)] from a
    dense trapezoid grid (accurate for the kinked, piecewise-linear g; Gauss-Hermite quadrature is not).
    Covariances with the linear variables (u_obs, rest) use Stein's identity per component."""
    G = _copula_tables(world, cohort)
    mbar, S = _mixture_moments(comps)
    d = np.sqrt(np.diag(S)[:p])
    Egg, Eg, EgY = np.zeros((p, p)), np.zeros(p), np.zeros((p, S.shape[0] - p))
    for w, mu, Ck in comps:
        az = (mu[:p] - mbar[:p]) / d
        Cz = Ck[:p, :p] / np.outer(d, d)
        sz = np.sqrt(np.diag(Cz))
        R = Cz / np.outer(sz, sz)
        gq = np.array([np.interp(az[i] + sz[i] * _QZ, _ZGRID, G[i]) for i in range(p)])   # p x grid
        B = (gq * _QW) @ _HERM.T                                                            # p x (K+1)
        cross = np.zeros((p, p))
        Rk = np.ones_like(R)
        for k in range(1, B.shape[1]):
            Rk = Rk * R
            cross += np.outer(B[:, k], B[:, k]) * Rk
        E2 = cross + np.outer(B[:, 0], B[:, 0])
        E2[np.diag_indices(p)] = (gq ** 2) @ _QW
        Egg += w * E2
        Eg += w * B[:, 0]
        CzY = Ck[:p, p:] / d[:, None]          # Cov(standardised z_i, Y)
        EgY += w * (np.outer(B[:, 0], mu[p:]) + CzY / sz[:, None] * B[:, 1][:, None])
    out = S.copy()
    out[:p, :p] = Egg - np.outer(Eg, Eg)
    out[:p, p:] = EgY - np.outer(Eg, mbar[p:])
    out[p:, :p] = out[:p, p:].T
    return out


def population_cov(world, model, cohort):
    """Joint population covariance of (panel z [p], u_obs [1], rest [M]) in one cohort: mixture over
    Braak stages (x batches) of the stage-specific Omega(s), latent loadings, composition loading on the
    decoys (mean and spread by stage) and batch means, then the copula map to the cohort's real marginals
    (copula_cov; skipped when the world has Gaussian marginals, marg None). Missingness, MNAR and outliers
    are not part of it (they act on the estimator, not on the population graph)."""
    p = len(world.panel)
    comps = _components(world, model, cohort)
    if world.cohorts[cohort]["marg"] is None:
        return _mixture_moments(comps)[1]
    return copula_cov(world, cohort, comps, p)


def truth_b(world, model, cohort, tier):
    """Population partial correlations of the panel under the tier's adjustment set:
    T0 intercept only; T1 + composition proxy u_obs; T2 + u_obs + the top-k principal components of
    the rest-of-proteome (k = number of latent factors; the population limit of the estimated factors)."""
    p = len(world.panel)
    S = population_cov(world, model, cohort)
    if tier == "T0":
        Sc = S[:p, :p]
    else:
        T = np.zeros((S.shape[0], 1))
        T[p, 0] = 1.0
        if tier == "T2":
            Srr = S[p + 1:, p + 1:]
            ev, V = np.linalg.eigh(Srr)
            W = V[:, np.argsort(ev)[::-1][:model["k_lat"]]]
            T2 = np.zeros((S.shape[0], W.shape[1]))
            T2[p + 1:] = W
            T = np.column_stack([T, T2])
        Szc = S[:p] @ T
        Scc = T.T @ S @ T
        Sc = S[:p, :p] - Szc @ np.linalg.solve(Scc, Szc.T)
    return partial_from_precision(np.linalg.inv(Sc))


def truth_b_pooled(world, model, tier, n_by_cohort):
    """Cohort truths combined as the meta-analysis does: n-weighted mean of Fisher z."""
    zs, ws = [], []
    for c, n in n_by_cohort.items():
        r = truth_b(world, model, c, tier)
        zs.append(np.arctanh(np.clip(r, -0.999999, 0.999999)))
        ws.append(n)
    out = np.tanh(np.average(np.array(zs), axis=0, weights=ws))
    np.fill_diagonal(out, 1.0)
    return out


def latent_pcs(rest, braak, lat, seed):
    """Sim analogue of adjust.latent_factors: regress recorded Braak out of the rest-of-proteome,
    parallel analysis for k, PC scores."""
    A = rest - rest.mean(0)
    b = np.asarray(braak, float)
    b = np.where(np.isfinite(b), b, np.nanmean(b))
    A = adjust._regress_out(A, b[:, None])
    k, _, _ = adjust.n_factors(A, lat["n_perm"], lat["quantile"], seed, lat["k_max"])
    U, S_, _ = np.linalg.svd(A - A.mean(0), full_matrices=False)
    return U[:, :k] * S_[:k], k


# --------------------------------------------------------------------------- one replicate
def _tier(res, uobs, tier, model=None, persons=None, cfg=None, seed=0):
    """T0: intercept; T1: + composition proxy; T2: + proxy + latent PCs estimated from the
    rest-of-proteome (needs model, persons, cfg). Returns {cohort: residuals}; for T2 also records
    the chosen k per cohort in model["k_hat"]."""
    out = {}
    for c, X in res.items():
        if tier == "T0":
            D = np.ones((len(X), 1))
        else:
            D = np.column_stack([np.ones(len(X)), uobs[c].values])
            if tier == "T2":
                pcs, k = latent_pcs(model["rest"][c], persons.loc[X.index, "braak"].values,
                                    cfg["latent"], C.seed(cfg, "simT2", seed, c))
                model.setdefault("k_hat", {})[c] = k
                D = np.column_stack([D, pcs])
        out[c] = adjust.residualise(X, D)
    return out


def run_one(cfg, world, dp, rep, n_perm=999, pooled=False, tiers=("T0", "T1"), cpss_pairs=0,
            n_boot=None, log=None):
    """n_boot: Stage 4 person bootstrap per cohort (None = analytic SEs only) and the Stage 6
    replication / lockbox bootstraps (None = 200). cpss_pairs > 0 also runs CPSS per cohort."""
    nb6 = 200 if n_boot is None else n_boot
    rng = np.random.default_rng(C.seed(cfg, "sim", dp["id"], rep))
    if dp.get("sweep"):              # 1-2 planted edges, nominal d_rho ~ U(0, that edge's capacity)
        sw = cfg["simulate"]["sweep"]
        k = int(rng.integers(sw["k_min"], sw["k_max"] + 1))
        E = world.pick_edges(k, rng, hub_frac=sw["hub_frac"])
        zero = bool(rng.random() < sw["p_zero"])
        nominal = {e: 0.0 if zero else float(rng.uniform(0, world.capacity[e])) for e in E["changed"]}
        dp = {**dp, "d_rho": nominal, "k_diff": k, "zero_dataset": zero}
    else:
        E = world.pick_edges(dp["k_diff"], rng)
        nominal = {e: dp["d_rho"] for e in E["changed"]}
    res, persons, uobs, achieved, model = generate(world, dp, E, rng)
    shrunk = {e: v for e, v in achieved.items() if v < nominal[e] - 1e-12}
    if shrunk and log:
        log(f"[{dp['id']} rep {rep}] PD margin: shrank {len(shrunk)}/{len(achieved)} planted edges; achieved "
            f"d_rho " + ", ".join(f"{world.panel[i]}-{world.panel[j]} {v:.3f}" for (i, j), v in shrunk.items()))
    P = world.panel
    p = len(P)
    iu = np.triu_indices(p, 1)
    truth = world.support[iu]
    true_rho = world.rho[iu]
    changed = np.zeros(len(truth), bool)
    pos = {e: k for k, e in enumerate(zip(*iu))}
    for e in E["changed"]:
        changed[pos[e]] = True
    dmask = np.isin(iu[0], world.decoy) | np.isin(iu[1], world.decoy)
    thr_b = cfg["simulate"]["truth_b"]["thresholds"]
    thr0 = cfg["simulate"]["truth_b"]["threshold"]
    out = []
    for tier in tiers:
        R = _tier(res, uobs, tier, model, persons, cfg, seed=f"{dp['id']}|{rep}")
        qof = lambda c: 0 if tier == "T0" else 1 + (model["k_hat"][c] if tier == "T2" else 0)
        # ---- Stage 4: analytic SEs, + person bootstrap and CPSS when asked
        per, cinfo = {}, {}
        for c, Rc in R.items():
            q = qof(c)
            rho, N, _ = ggm.precision_partial(Rc.values, q)
            per[c] = dict(proteins=P, rho=rho, n_ij=N, se_z=ggm.fisher_se(N, p, q))
            r4 = np.random.default_rng(C.seed(cfg, "sim4", dp["id"], rep, tier, c))
            if n_boot:
                per[c]["lo"], per[c]["hi"], per[c]["se_z_boot"] = ggm.bootstrap(
                    Rc.values, q, n_boot, r4, cfg["ggm"]["ci"])
            if cpss_pairs:
                cp, ci = cfg["cpss"], {}
                per[c]["pi"] = ggm.cpss(Rc.values, cp["q_sel"], cpss_pairs, r4, cfg["missing"]["min_pair_n"],
                                        cp["bisect_iter"], cp["glasso_max_iter"], cp["glasso_tol"], info=ci,
                                        enet_tol=cp["glasso_enet_tol"], mode=cp["glasso_mode"],
                                        log=(lambda m, c=c: log(f"[{dp['id']} rep {rep} {tier} {c}]{m}"))
                                        if log else None)
                cinfo[c] = ci
        et = meta.edge_table(P, per, tier, cfg["ggm"]["ci"])
        sel = et.q_fdr.values < cfg["fdr"]
        tp = (sel & truth).sum()
        cover = ((et.lo_pooled.values <= true_rho) & (true_rho <= et.hi_pooled.values))[~changed]
        # ---- two truths: A = biological graph (world.support); B = population partial correlations of
        # the data-generating model under this tier's adjustment set
        rB = truth_b_pooled(world, model, tier, {c: len(Rc) for c, Rc in R.items()})[iu]
        b_on = np.abs(rB) >= thr0
        spur = sel & ~truth
        two = dict(n_true_B=int(b_on.sum()), recall_B=float((sel & b_on).sum() / max(b_on.sum(), 1)),
                   spurious_A=int(spur.sum()), spurious_A_decoy=int((spur & dmask).sum()),
                   coverage_B=float(((et.lo_pooled.values <= rB) & (rB <= et.hi_pooled.values)).mean()),
                   k_hat=float(np.mean(list(model["k_hat"].values()))) if tier == "T2" else np.nan,
                   **{f"fdp_B{t:g}": float((sel & (np.abs(rB) < t)).sum() / max(sel.sum(), 1)) for t in thr_b})
        dpb = {k: v for k, v in dp.items() if k not in ("id", "d_rho")}
        base = dict(design=dp["id"], rep=rep, tier=tier, **dpb,
                    d_rho=dp["d_rho"] if np.isscalar(dp["d_rho"]) else np.nan,
                    d_rho_achieved_mean=float(np.mean(list(achieved.values()))) if achieved else np.nan,
                    d_rho_achieved_min=float(min(achieved.values())) if achieved else np.nan,
                    n_shrunk=len(shrunk))
        if cpss_pairs:
            st_ = et.pi_mean.values >= cfg["cpss"]["threshold"]
            sp_ = st_ & ~truth
            two.update(cpss_spurious_A=int(sp_.sum()), cpss_spurious_A_decoy=int((sp_ & dmask).sum()),
                       **{f"cpss_fdp_B{t:g}": float((st_ & (np.abs(rB) < t)).sum() / max(st_.sum(), 1))
                          for t in thr_b})
        out.append({**base, **two, "kind": "static", "selected": int(sel.sum()), "tp": int(tp),
                    "precision": tp / sel.sum() if sel.sum() else np.nan,
                    "recall": tp / truth.sum(), "fdp": 1 - tp / sel.sum() if sel.sum() else 0.0,
                    "coverage": float(cover.mean()), "n_true": int(truth.sum()),
                    **({"cpss_stable": int(st_.sum()), "cpss_tp": int((st_ & truth).sum()),
                        "cpss_alpha": {c: i["alpha"] for c, i in cinfo.items()},
                        "cpss_failed": sum(i["halves_failed"] for i in cinfo.values()),
                        "cpss_fits": sum(i["fits"] for i in cinfo.values()),
                        "cpss_fits_warned": sum(i["fits_warned"] for i in cinfo.values()),
                        "cpss_edges_full": {c: i["edges_full"] for c, i in cinfo.items()},
                        "cpss_stable_by_cohort": {c: int((et[f"pi_{c}"].values >= cfg["cpss"]["threshold"]).sum())
                                                  for c in cinfo}}
                       if cpss_pairs and (st_ := et.pi_mean.values >= cfg["cpss"]["threshold"]) is not None
                       else {})})
        # ---- Stage 6: discovery (Diverse) + replication (others, each, then meta)
        tested = [("changed_hub" if e in E["hub"] else "changed_nonhub", e) for e in E["changed"]] + \
                 [("null", e) for e in E["null"]] + [("decoy", e) for e in E["decoy"]]
        edges = [(P[i], P[j]) for _, (i, j) in tested]
        role = persons.role
        disc = {c: Rc[role.reindex(Rc.index).eq("discovery").values] for c, Rc in R.items()}
        disc = {c: d for c, d in disc.items() if len(d)}
        sf = lambda e: C.seed(cfg, "sim6", dp["id"], rep, tier, e[0], e[1])
        T = stage_tests.test_edges(disc, persons, edges, cfg, sf, n_perm=n_perm, n_boot=0)
        reps = []
        for c, Rc in R.items():
            Rr = Rc[role.reindex(Rc.index).eq("replication").values]
            if len(Rr):
                t = stage_tests.test_edges({c: Rr}, persons, edges, cfg, sf, n_perm=0, n_boot=nb6)
                reps.append(t)
        RM = stage_tests.replication_meta(reps, T)
        T = T.merge(RM, on="edge", how="left")
        alpha = 0.05 / 20                               # the pilot used the original 20-edge family
        # ---- pooled variant: discovery on every cohort (common gamma, cohort-specific a_c, b_c,
        # permutation within cohort x APOE4), confirmation on a held-out 20% of Diverse (lockbox-like)
        PT = None
        if pooled:
            dv = R["Diverse"].index
            hold = pd.Index(rng.choice(dv, int(round(0.2 * len(dv))), replace=False))
            pool = {c: (Rc.drop(hold) if c == "Diverse" else Rc) for c, Rc in R.items()}
            PT = stage_tests.test_edges(pool, persons, edges, cfg, sf, n_perm=n_perm, n_boot=0)
            lb = stage_tests.test_edges({"Diverse": R["Diverse"].loc[hold]}, persons, edges, cfg, sf,
                                        n_perm=0, n_boot=nb6)
            PT = PT.merge(stage_tests.replication_meta([lb], PT), on="edge", how="left")
        for k, ((kind, eij), (_, r)) in enumerate(zip(tested, T.iterrows())):
            disc_pass = bool(r.p_perm <= alpha)
            rep_ok = bool(r.p_one_sided_rep < 0.05 and np.sign(r.gamma_rep) == np.sign(r.gamma))
            row = {**base, "kind": kind, "edge": r.edge, "p_disc": r.p_perm, "gamma": r.gamma,
                   "rep_ok": rep_ok, "pass_disc": disc_pass, "pass_both": disc_pass and rep_ok,
                   "p_disc_nominal": bool(r.p_perm <= 0.05),
                   "d_rho_edge": achieved.get(eij, 0.0), "d_rho_nominal_edge": nominal.get(eij, 0.0)}
            if PT is not None:
                q = PT.iloc[k]
                row.update(p_pool=q.p_perm, gamma_pool=q.gamma,
                           lock_ok=bool(q.p_one_sided_rep < 0.05 and np.sign(q.gamma_rep) == np.sign(q.gamma)))
            out.append(row)
    return out


# --------------------------------------------------------------------------- MDC study
def max_achievable(world, cap=1.0):
    """Largest stage change each truth edge can carry alone under the PD margin and correlation ceiling."""
    iu = np.triu_indices(len(world.panel), 1)
    margin = world.cfg["simulate"]["pd_margin"]
    rows = []
    for i, j in zip(*iu):
        if not world.support[i, j]:
            continue
        _, a = omega_of_s(world, [(i, j)], cap, margin)
        rows.append(dict(edge=f"{world.panel[i]}--{world.panel[j]}", i=int(i), j=int(j),
                         hub=bool(world.hub in (i, j)), rho0=float(world.rho[i, j]),
                         decoy_endpoint=bool({int(i), int(j)} & set(world.decoy.tolist())),
                         max_d_rho=float(a[(i, j)])))
    return pd.DataFrame(rows)


def run_mdc(cfg, world, rep, n_perm=999, log=None):
    """One MDC dataset (T1, scenario base, real n): 1-2 planted stage-varying edges with nominal
    d_rho ~ U(0, d_rho_max) each, or all 0 in a share p_zero of datasets; pooled-discovery Stage 6 on the
    planted edges, 4 static null edges and the 2 decoy pairs. One row per tested edge."""
    mc = cfg["simulate"]["mdc"]
    rng = np.random.default_rng(C.seed(cfg, "mdc", rep, world.truth_shrink))
    zero = bool(rng.random() < mc["p_zero"])
    k = int(rng.integers(mc["k_min"], mc["k_max"] + 1))
    E = world.pick_edges(k, rng, hub_frac=mc["hub_frac"])
    nominal = {e: 0.0 if zero else float(rng.uniform(0, mc["d_rho_max"])) for e in E["changed"]}
    dp = dict(id=f"mdc{rep}", scen="base", d_rho=nominal, n_mult=1.0, latent=0.0, k_diff=k)
    res, persons, uobs, achieved, _ = generate(world, dp, E, rng)
    R = _tier(res, uobs, "T1")
    P = world.panel
    tested = [("changed_hub" if e in E["hub"] else "changed_nonhub", e) for e in E["changed"]] + \
             [("null", e) for e in E["null"]] + [("decoy", e) for e in E["decoy"]]
    edges = [(P[i], P[j]) for _, (i, j) in tested]
    sf = lambda e: C.seed(cfg, "mdc6", rep, world.truth_shrink, e[0], e[1])
    T = stage_tests.test_edges(R, persons, edges, cfg, sf, n_perm=n_perm, n_boot=0)
    inr = persons.braak.between(*cfg["stage6"]["braak_range"])
    allX = pd.concat(R.values())
    allX = allX[inr.reindex(allX.index).fillna(False).values]
    out = []
    for (kind, (i, j)), (_, r) in zip(tested, T.iterrows()):
        miss = float(allX.iloc[:, [i, j]].isna().any(axis=1).mean())
        out.append(dict(rep=rep, truth_shrink=world.truth_shrink, zero_dataset=zero, k_planted=k, kind=kind,
                        edge=r.edge, hub=bool(world.hub in (i, j)), rho0=float(world.rho[i, j]),
                        nominal=nominal.get((i, j), 0.0), achieved=achieved.get((i, j), 0.0),
                        miss=miss, n=r.get("n", np.nan), gamma=r.get("gamma", np.nan),
                        p=r.get("p_perm", np.nan)))
    if log:
        log(f"[mdc rep {rep}] k={k}{' (zero)' if zero else ''}: " + ", ".join(
            f"{P[i]}-{P[j]} {nominal[(i, j)]:.3f}->{achieved[(i, j)]:.3f}" for i, j in E["changed"]))
    return out


# --------------------------------------------------------------------------- pilot
def pilot_design():
    pts = []
    for d_rho, n_mult, latent in itertools.product([0.0, 0.1, 0.2, 0.3, 0.4], [1.0, 2.0], [0.0, 1.0]):
        pts.append(dict(id=f"d{d_rho}_n{n_mult}_l{latent}", d_rho=d_rho, n_mult=n_mult,
                        latent=latent, k_diff=8))
    return pts


def power_design():
    """Stage 6 options at the real n: family size x (Diverse-only vs pooled discovery)."""
    return [dict(id=f"pw_d{d}_l{l}", d_rho=d, n_mult=1.0, latent=l, k_diff=8)
            for d, l in itertools.product([0.0, 0.1, 0.2, 0.3, 0.4], [0.0, 1.0])]


SCENARIOS = ("base", "step", "flip", "diverse_only", "braak_noise", "mnar", "batch", "outliers",
             "decoy_strong")


def blindspot_design():
    """Stress scenarios at the real n, no latent factors; both Stage 6 designs scored per dataset."""
    return [dict(id=f"bs_{sc}_d{d}", scen=sc, d_rho=d, n_mult=1.0, latent=0.0, k_diff=8)
            for sc, d in itertools.product(SCENARIOS, [0.0, 0.3, 0.4])]


def sweep_design(cfg):
    """Full sweep: scenario x latent {off, on} x composition-proxy reliability. Each dataset plants 1-2
    edges with nominal d_rho ~ U(0, edge capacity) (run_one, dp["sweep"])."""
    sw = cfg["simulate"]["sweep"]
    return [dict(id=f"sw_{sc}_l{l:g}_r{r:g}", scen=sc, latent=float(l), reliability=float(r), n_mult=1.0,
                 sweep=True, k_diff=0, d_rho=0.0)
            for sc, l, r in itertools.product(SCENARIOS, sw["latent"], sw["reliability"])]


def summarise_sweep(df, alpha=0.05, n_secondary=3):
    keys = ["scen", "latent", "reliability", "tier"]
    s = df[df.kind == "static"].copy()
    fdp_cols = [c for c in s.columns if c.startswith("fdp_B") or c.startswith("cpss_fdp_B")]
    agg = {c: (c, "mean") for c in fdp_cols + ["fdp", "spurious_A", "recall_B", "n_true_B", "coverage_B",
                                                 "k_hat", "selected", "cpss_stable", "cpss_spurious_A"]
           if c in s}
    agg.update(spurious_A_decoy_sum=("spurious_A_decoy", "sum"), spurious_A_sum=("spurious_A", "sum"),
               n=("rep", "size"))
    if "cpss_fits_warned" in s:
        agg["cpss_fits_warned"] = ("cpss_fits_warned", "sum")
    st = s.groupby(keys).agg(**agg).reset_index()
    st["decoy_share"] = st.spurious_A_decoy_sum / st.spurious_A_sum.where(st.spurious_A_sum > 0)
    st = st.drop(columns=["spurious_A_decoy_sum", "spurious_A_sum"])
    e = df[df.kind.isin(EDGE_KINDS)].copy()
    e["changed"] = e.d_rho_edge > 0
    e["pool_primary"] = e.p_pool <= alpha
    e["pool_secondary"] = e.p_pool <= alpha / n_secondary
    e["dbin"] = pd.cut(e.d_rho_edge, [-1e-9, 0, 0.1, 0.2, 0.3, 0.4, 1.0])
    s6 = e.groupby(keys + ["dbin"], observed=True).agg(
        pool_primary=("pool_primary", "mean"), pool_secondary=("pool_secondary", "mean"),
        div_pass=("pass_disc", "mean"), n=("p_pool", "size")).reset_index()
    s6["dbin"] = s6.dbin.astype(str)
    return st, s6


FAMILIES = (20, 8, 4, 1)


def summarise_power(df):
    e = df[df.kind.isin(EDGE_KINDS)].copy()
    agg = {}
    for m in FAMILIES:
        a = 0.05 / m
        e[f"div_m{m}"] = (e.p_disc <= a) & e.rep_ok
        e[f"pool_m{m}"] = (e.p_pool <= a) & e.lock_ok
        e[f"poolD_m{m}"] = e.p_pool <= a
        e[f"divD_m{m}"] = e.p_disc <= a
        agg.update({c: (c, "mean") for c in (f"div_m{m}", f"pool_m{m}", f"poolD_m{m}", f"divD_m{m}")})
    keys = ["scen"] if "scen" in e else []
    return e.groupby(keys + ["tier", "d_rho", "latent", "kind"]).agg(**agg, n=("p_disc", "size")).reset_index()


_W = {}


def _new_run_dir(cfg, cfg_path, argv, **extra):
    """sim_runs/<UTC timestamp>_<git short hash>/ with the config (as given and as loaded) beside it."""
    import json
    import shutil
    from datetime import datetime, timezone
    from .provenance import git_state
    commit, dirty = git_state()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    d = C.path({"paths": {"r": cfg["simulate"]["runs_dir"]}}, "r") / f"{stamp}_{commit[:7]}"
    d.mkdir(parents=True, exist_ok=False)
    shutil.copy2(cfg_path, d / "config.yaml")
    (d / "run.json").write_text(json.dumps(dict(
        argv=list(sys.argv if argv is None else argv), git_commit=commit, git_dirty=dirty,
        config_sha256=cfg["_sha256"], started_utc=stamp, **extra), indent=2), encoding="utf-8")
    return d


def _tee(path):
    """Copy everything printed to stdout into the run folder's log too."""
    f = open(path, "a", encoding="utf-8", buffering=1)
    out = sys.stdout

    class T:
        def write(self, x):
            out.write(x); f.write(x)

        def flush(self):
            out.flush(); f.flush()
    sys.stdout = T()


def _init(cfg_path, seed, truth_shrink=None, capacity=None):
    cfg = C.load(cfg_path)
    w = World(cfg, seed=seed, truth_shrink=truth_shrink)
    w.capacity = capacity
    _W.update(cfg=cfg, world=w)


def _job_mdc(args):
    rep, n_perm = args
    t0, logs = time.time(), []
    try:
        rows = run_mdc(_W["cfg"], _W["world"], rep, n_perm, log=logs.append)
    except DatasetRejected as e:
        logs.append(f"[mdc rep {rep}] DATASET REJECTED: {e}")
        rows = [{"rep": rep, "kind": "rejected", "reason": str(e)}]
    return rows, f"mdc{rep}", rep, time.time() - t0, logs, {v: os.environ.get(v) for v in BLAS_VARS}


def _job(args):
    dp, rep, n_perm, power, cpss_pairs, n_boot = args
    t0, logs = time.time(), []
    kw = dict(cpss_pairs=cpss_pairs, n_boot=n_boot, log=logs.append)
    try:
        if dp.get("sweep"):              # T2 only where latent factors exist
            tiers = ("T0", "T1", "T2") if dp["latent"] > 0 else ("T0", "T1")
            rows = run_one(_W["cfg"], _W["world"], dp, rep, n_perm, pooled=True, tiers=tiers, **kw)
        elif power:
            rows = run_one(_W["cfg"], _W["world"], dp, rep, n_perm, pooled=True, tiers=("T1",), **kw)
        else:                            # pilot: both tiers, both Stage 6 designs (pooled = adopted design)
            rows = run_one(_W["cfg"], _W["world"], dp, rep, n_perm, pooled=True, **kw)
    except DatasetRejected as e:
        logs.append(f"[{dp['id']} rep {rep}] DATASET REJECTED: {e}")
        rows = [{"design": dp["id"], "rep": rep, **{k: v for k, v in dp.items() if k != "id"},
                 "kind": "rejected", "reason": str(e)}]
    return rows, dp["id"], rep, time.time() - t0, logs, {v: os.environ.get(v) for v in BLAS_VARS}


def summarise(df, alpha=0.05, n_secondary=3):
    """Static (Stage 4) recovery per design point, and Stage 6 pass rates per edge kind: the original
    Diverse-only design (alpha 0.05/20, + replication) and the adopted pooled design (primary alpha,
    secondary alpha / n_secondary; no gate)."""
    s = df[df.kind == "static"].copy()
    agg = dict(precision=("precision", "mean"), recall=("recall", "mean"), fdp=("fdp", "mean"),
               coverage=("coverage", "mean"), selected=("selected", "mean"),
               d_rho_achieved=("d_rho_achieved_mean", "mean"))
    if "cpss_stable" in s:
        s["cpss_fp"] = s.cpss_stable - s.cpss_tp
        agg.update(cpss_stable=("cpss_stable", "mean"), cpss_tp=("cpss_tp", "mean"), cpss_fp=("cpss_fp", "mean"),
                   cpss_fits=("cpss_fits", "sum"), cpss_fits_warned=("cpss_fits_warned", "sum"))
    st = s.groupby(["design", "tier", "d_rho", "n_mult", "latent"]).agg(**agg).reset_index()
    e = df[df.kind.isin(EDGE_KINDS)].copy()
    e["pool_primary"] = e.p_pool <= alpha
    e["pool_secondary"] = e.p_pool <= alpha / n_secondary
    e = e.groupby(["tier", "d_rho", "n_mult", "latent", "kind"]).agg(
        d_rho_edge=("d_rho_edge", "mean"), div_pass=("pass_disc", "mean"), div_pass_rep=("pass_both", "mean"),
        div_nominal=("p_disc_nominal", "mean"), pool_primary=("pool_primary", "mean"),
        pool_secondary=("pool_secondary", "mean"), n=("pass_disc", "size")).reset_index()
    return st, e


def main(argv=None):
    ap = argparse.ArgumentParser(prog="chronos2.simulate")
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--power", action="store_true", help="Stage 6 family-size / pooled-discovery study")
    ap.add_argument("--blindspot", action="store_true", help="stress scenarios, both Stage 6 designs")
    ap.add_argument("--mdc", action="store_true", help="minimum-detectable-change power study")
    ap.add_argument("--sweep", action="store_true", help="full sweep: scenario x latent x proxy reliability")
    ap.add_argument("--validate-truth-b", action="store_true", help="truth B: analytic vs Monte Carlo")
    ap.add_argument("--mc-n", type=int, default=200000, help="Monte Carlo n per cohort for --validate-truth-b")
    ap.add_argument("--n-datasets", type=int, default=None, help="MDC datasets (default config)")
    ap.add_argument("--truth-shrink", type=float, default=None, help="shrink the truth correlation toward I")
    ap.add_argument("--label", default="", help="free-text label stored in run.json")
    ap.add_argument("--config", default=str(C.DEFAULT))
    ap.add_argument("--reps", type=int, default=None, help="reps per design point (pilot 30; sweep: config)")
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--n-perm", type=int, default=999)
    ap.add_argument("--points", nargs="*", help="design ids to run (default: all)")
    ap.add_argument("--cpss-pairs", type=int, default=0, help="CPSS complementary pairs per cohort (0 = off)")
    ap.add_argument("--n-boot", type=int, default=None, help="Stage 4 + Stage 6 bootstrap draws")
    a = ap.parse_args(argv)
    cfg = C.load(a.config)
    pts = (sweep_design(cfg) if a.sweep else blindspot_design() if a.blindspot else power_design() if a.power
           else pilot_design())
    if a.reps is None:
        a.reps = cfg["simulate"]["sweep"]["reps"] if a.sweep else 30
    a.power = a.power or a.blindspot
    tag = "blindspot" if a.blindspot else "power"
    if a.points:
        pts = [p for p in pts if p["id"] in a.points]
    w = World(cfg, seed=cfg["seed"], truth_shrink=a.truth_shrink)
    run_dir = _new_run_dir(cfg, a.config, argv, label=a.label, truth_shrink=w.truth_shrink)
    _tee(run_dir / "run.log")
    print(f"run folder: {run_dir}", flush=True)
    print(f"truth: {len(w.panel)} proteins, {w.n_edges} stable edges, hub={w.panel[w.hub]}, "
          f"decoy={[w.panel[i] for i in w.decoy]} [{w.decoy_note}]", flush=True)
    print(f"marginal-r ceiling {cfg['simulate']['max_marginal_r']}; exceptions: {w.r_ceiling_note or 'none'}", flush=True)
    if a.mdc:
        return _main_mdc(a, cfg, w, run_dir)
    if a.validate_truth_b:
        return validate_truth_b(cfg, w, a.mc_n, run_dir)
    cap = None
    if a.sweep:
        capdf = max_achievable(w)
        cap = {(int(r.i), int(r.j)): float(r.max_d_rho) for r in capdf.itertuples()}
        write_parquet(capdf, run_dir / "edge_max_d_rho.parquet",
                      meta_block(cfg, [C.path(cfg, "work") / "persons.parquet"], stage=10, kind="sweep"))
        print(f"edge capacity (max achievable d_rho alone), quantiles 10/50/90: "
              f"{capdf.max_d_rho.quantile([.1, .5, .9]).round(3).tolist()}", flush=True)
    if a.points and len(pts) != len(a.points):
        sys.exit(f"unknown design ids: {set(a.points) - {p['id'] for p in pts}}")
    for v in BLAS_VARS:                  # spawned workers inherit this environment
        os.environ[v] = "1"
    jobs = [(dp, r, a.n_perm, a.power, a.cpss_pairs, a.n_boot) for dp in pts for r in range(a.reps)]
    print(f"{len(pts)} design points x {a.reps} reps = {len(jobs)} datasets on {a.jobs} workers", flush=True)
    t0, rows, done = time.time(), [], 0
    with ProcessPoolExecutor(a.jobs, initializer=_init,
                             initargs=(a.config, cfg["seed"], a.truth_shrink, cap)) as ex:
        for f in as_completed([ex.submit(_job, j) for j in jobs]):
            r, pid, rep, secs, logs, env = f.result()
            rows += r
            done += 1
            for m in logs:
                if not a.sweep or "REJECTED" in m or ("convergence warnings" in m and " 0 with conv" not in m):
                    print(m, flush=True)
            if a.reps == 1 or len(jobs) <= 20:
                print(f"  {pid} rep {rep}: {secs:.1f}s  (BLAS threads {set(env.values())})", flush=True)
            if done % max(1, len(jobs) // 20) == 0:
                print(f"  {done}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    df = pd.DataFrame(rows)
    o = run_dir
    if a.sweep:
        st, s6 = summarise_sweep(df)
        m = meta_block(cfg, [C.path(cfg, "work") / "persons.parquet"], stage=10, kind="sweep", reps=a.reps,
                       n_perm=a.n_perm, cpss_pairs=a.cpss_pairs)
        for name, d in (("raw", df), ("static", st), ("stage6", s6)):
            write_parquet(d, o / f"sim_sweep_{name}.parquet", m)
        print(f"done: {len(jobs)} datasets, {int((df.kind == 'rejected').sum())} rejected, "
              f"{time.time() - t0:.0f}s", flush=True)
        with pd.option_context("display.width", 250, "display.max_rows", 500):
            print(st.round(3).to_string(index=False))
        return
    if a.power:
        e = summarise_power(df)
        m = meta_block(cfg, [C.path(cfg, "work") / "persons.parquet"], stage=10, kind=tag,
                       reps=a.reps, n_perm=a.n_perm, families=list(FAMILIES), lockbox_frac=0.2)
        write_parquet(df, o / f"sim_{tag}_raw.parquet", m)
        write_parquet(e, o / f"sim_{tag}_stage6.parquet", m)
        with pd.option_context("display.width", 250, "display.max_rows", 200):
            print(e.round(3).to_string(index=False))
        return
    st, e = summarise(df)
    m = meta_block(cfg, [C.path(cfg, "work") / "persons.parquet", C.path(cfg, "out") / "edges_T0.parquet"],
                   stage=10, kind="pilot", reps=a.reps, n_perm=a.n_perm, truth_edges=w.n_edges,
                   hub=w.panel[w.hub], decoy=[w.panel[i] for i in w.decoy])
    write_parquet(df, o / "sim_pilot_raw.parquet", m)
    write_parquet(st, o / "sim_pilot_static.parquet", m)
    write_parquet(e, o / "sim_pilot_stage6.parquet", m)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(st.round(3).to_string(index=False))
        print(e.round(3).to_string(index=False))


def validate_truth_b(cfg, w, n, run_dir):
    """Analytic truth B vs Monte Carlo (n per cohort, Gaussian scale, no missingness): sample partial
    correlations of the tier residuals against truth_b, per scenario, cohort and tier. Then the same for
    the base scenario with the real-marginal copula on, to show what the analytic truth leaves out."""
    import copy
    w = copy.copy(w)
    w.capacity = {(int(r.i), int(r.j)): float(r.max_d_rho) for r in max_achievable(w).itertuples()}
    thr = cfg["simulate"]["truth_b"]["threshold"]
    iu = np.triu_indices(len(w.panel), 1)
    rows = []
    cases = ([(sc, False) for sc in ("base", "batch", "flip", "step", "decoy_strong")]
             + [(sc, True) for sc in ("base", "batch", "decoy_strong")])
    for scen, copula in cases:
        wc = copy.copy(w)
        wc.cohorts = {c: dict(v, mask=np.zeros_like(v["mask"]), marg=v["marg"] if copula else None)
                      for c, v in w.cohorts.items()}
        rng = np.random.default_rng(C.seed(cfg, "truthB-val", scen, copula))
        E = wc.pick_edges(2, rng, hub_frac=0.5)
        dp = dict(id=f"val_{scen}", scen=scen, latent=1.0, reliability=0.7, n_mult=1.0, n_abs=n, k_diff=2,
                  d_rho={e: wc.capacity[e] for e in E["changed"]})
        t0 = time.time()
        res, persons, uobs, achieved, model = generate(wc, dp, E, rng)
        for tier in ("T0", "T1", "T2"):
            R = _tier(res, uobs, tier, model, persons, cfg, seed="val")
            for c, Rc in R.items():
                A = Rc.values
                emp = ggm.partial_corr(ggm.cov_to_corr(np.cov(A, rowvar=False)))[iu]
                pop = truth_b(wc, model, c, tier)[iu]
                d = np.abs(emp - pop)
                on_p, on_e = np.abs(pop) >= thr, np.abs(emp) >= thr
                flip = on_p != on_e
                far = np.abs(np.abs(pop) - thr) > 4 / np.sqrt(len(A))
                rows.append(dict(scen=scen, copula=copula, tier=tier, cohort=c, n=len(A),
                                 k_hat=model.get("k_hat", {}).get(c, np.nan) if tier == "T2" else np.nan,
                                 max_abs_diff=float(d.max()), mean_abs_diff=float(d.mean()),
                                 rmse=float(np.sqrt((d ** 2).mean())), se_expected=float(1 / np.sqrt(len(A))),
                                 n_edges_B=int(on_p.sum()), n_class_diff=int(flip.sum()),
                                 n_class_diff_far=int((flip & far).sum()),
                                 achieved=";".join(f"{w.panel[i]}-{w.panel[j]} {v:.3f}"
                                                   for (i, j), v in achieved.items())))
        print(f"  {scen}{' + copula' if copula else ''}: {time.time() - t0:.0f}s", flush=True)
        del res, model
    df = pd.DataFrame(rows)
    write_parquet(df, run_dir / "truth_b_validation.parquet",
                  meta_block(cfg, [C.path(cfg, "work") / "persons.parquet"], stage=10,
                             kind="truth_b_validation", n=n))
    with pd.option_context("display.width", 250, "display.max_rows", 200):
        print(df.drop(columns=["achieved"]).round(4).to_string(index=False))
    return df


def _main_mdc(a, cfg, w, run_dir):
    for v in BLAS_VARS:
        os.environ[v] = "1"
    n = a.n_datasets or cfg["simulate"]["mdc"]["n_datasets"]
    cap = max_achievable(w)
    m = meta_block(cfg, [C.path(cfg, "work") / "persons.parquet"], stage=10, kind="mdc", label=a.label,
                   truth_shrink=w.truth_shrink, n_datasets=n, n_perm=a.n_perm)
    write_parquet(cap, run_dir / "edge_max_d_rho.parquet", m)
    q = cap.max_d_rho.quantile([.1, .25, .5, .75, .9]).round(3).tolist()
    print(f"truth shrink {w.truth_shrink}; max achievable d_rho per edge (alone), quantiles 10/25/50/75/90: {q}",
          flush=True)
    print(f"{n} MDC datasets on {a.jobs} workers", flush=True)
    t0, rows, done = time.time(), [], 0
    with ProcessPoolExecutor(a.jobs, initializer=_init, initargs=(a.config, cfg["seed"], a.truth_shrink)) as ex:
        for f in as_completed([ex.submit(_job_mdc, (r, a.n_perm)) for r in range(n)]):
            r, pid, rep, secs, logs, env = f.result()
            rows += r
            done += 1
            if n <= 20:
                for msg in logs:
                    print(msg, flush=True)
                print(f"  {pid}: {secs:.1f}s", flush=True)
            elif any("REJECTED" in msg for msg in logs):
                print(*[msg for msg in logs if "REJECTED" in msg], flush=True)
            if done % max(1, n // 20) == 0:
                print(f"  {done}/{n} ({time.time() - t0:.0f}s)", flush=True)
    df = pd.DataFrame(rows)
    write_parquet(df, run_dir / "mdc_edges.parquet", m)
    print(f"done: {len(df)} tested edges, {int((df.kind == 'rejected').sum())} rejected datasets, "
          f"{time.time() - t0:.0f}s -> {run_dir}", flush=True)


if __name__ == "__main__":
    main()
