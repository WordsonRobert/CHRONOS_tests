"""Unit tests that must pass before anything runs on real data.

  .venv/Scripts/python -m pytest chronos2/tests -q            # fast
  .venv/Scripts/python -m pytest chronos2/tests -q -m slow    # calibration + recovery (minutes)
"""
import numpy as np
import pandas as pd
import pytest
from scipy.stats import kstest

from chronos2 import adjust, config as C, ggm, harmonise, meta, missing, stage_tests


def toy(n=400, p=8, seed=0):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(p, p)) * (rng.random((p, p)) < 0.3)
    Th = A @ A.T + p * np.eye(p) * 0.3
    S = np.linalg.inv(Th)
    return rng.multivariate_normal(np.zeros(p), S, n), Th


# --------------------------------------------------------------------------- Stage 4 maths
def test_partial_corr_matches_pingouin():
    pg = pytest.importorskip("pingouin")
    X, _ = toy()
    df = pd.DataFrame(X, columns=[f"x{i}" for i in range(X.shape[1])])
    R = ggm.partial_corr(np.cov(X, rowvar=False))
    for i, j in [(0, 1), (2, 5), (3, 7)]:
        cov = [c for k, c in enumerate(df.columns) if k not in (i, j)]
        ref = pg.partial_corr(df, x=f"x{i}", y=f"x{j}", covar=cov)["r"].iloc[0]
        assert abs(R[i, j] - ref) < 1e-10


def test_meta_dl_matches_statsmodels_and_i2_zero():
    sm = pytest.importorskip("statsmodels.stats.meta_analysis")
    z = np.array([0.30, 0.10, 0.45, 0.22])
    se = np.array([0.08, 0.12, 0.10, 0.15])
    zr, ser, I2, Q, tau2 = meta.meta_dl(z, se)
    ref = sm.combine_effects(z, se ** 2, method_re="dl")
    assert abs(zr - ref.mean_effect_re) < 1e-10
    assert abs(ser - ref.sd_eff_w_re) < 1e-10
    assert abs(tau2 - ref.tau2) < 1e-10
    assert abs(Q - ref.q) < 1e-10
    assert meta.meta_dl(np.full(3, 0.2), np.array([0.1, 0.1, 0.1]))[2] == 0.0


def test_bh_matches_statsmodels():
    from statsmodels.stats.multitest import multipletests
    p = np.random.default_rng(1).random(200) ** 2
    assert np.allclose(meta.bh(p), multipletests(p, method="fdr_bh")[1])


def test_pairwise_cov_pd_and_complete_case():
    X, _ = toy()
    C0, N, low = missing.pairwise_cov(X)
    assert np.allclose(C0, np.cov(X, rowvar=False), atol=1e-10)
    assert (N == len(X)).all() and low == 0
    Xm = X.copy()
    rng = np.random.default_rng(2)
    Xm[rng.random(Xm.shape) < 0.3] = np.nan
    C1, N1, _ = missing.pairwise_cov(Xm)
    assert np.linalg.eigvalsh(C1).min() > 0
    assert np.allclose(C1, C1.T)
    i, j = 0, 1
    ok = np.isfinite(Xm[:, i]) & np.isfinite(Xm[:, j])
    assert N1[i, j] == ok.sum()


def test_fisher_se_and_unshrunk_branch():
    X, Th = toy(n=600)
    rho, N, info = ggm.precision_partial(X, q=0)
    assert info["method"] == "unshrunk"
    d = np.sqrt(np.diag(Th))
    true = -Th / np.outer(d, d)
    iu = np.triu_indices(len(Th), 1)
    se = ggm.fisher_se(N, len(Th), 0)[iu]
    zerr = (np.arctanh(rho[iu]) - np.arctanh(true[iu])) / se
    assert np.abs(zerr).max() < 4.5
    _, _, info2 = ggm.precision_partial(X[:12], q=0)
    assert info2["method"].startswith("ledoit_wolf")


def test_cpss_selects_true_edges():
    X, Th = toy(n=800, p=10, seed=3)
    pi = ggm.cpss(X, q_sel=5, n_pairs=5, rng=np.random.default_rng(0))
    iu = np.triu_indices(10, 1)
    true = np.abs(Th[iu]) > 1e-9
    assert pi.shape == (45,)
    assert pi[true].mean() > pi[~true].mean()


def test_n_factors_finds_planted_rank():
    rng = np.random.default_rng(0)
    L = rng.normal(size=(3, 200))
    F = rng.normal(size=(300, 3)) * 3
    R = F @ L + rng.normal(size=(300, 200))
    k, _, _ = adjust.n_factors(R, n_perm=10, seed=1)
    assert k == 3


def test_residualise_removes_covariates():
    rng = np.random.default_rng(0)
    D = np.column_stack([np.ones(200), rng.normal(size=(200, 2))])
    X = D @ rng.normal(size=(3, 5)) + rng.normal(size=(200, 5))
    X[rng.random(X.shape) < 0.1] = np.nan
    R = adjust.residualise(X, D)
    for j in range(5):
        ok = np.isfinite(R[:, j])
        assert np.abs(D[ok].T @ R[ok, j]).max() < 1e-8


# --------------------------------------------------------------------------- harmonisation
def _cfg():
    return C.load()


def test_harmonise_shared_donors_and_stage_direction():
    cfg = _cfg()
    rng = np.random.default_rng(0)

    def cohort(ids):
        n = len(ids)
        br = rng.integers(0, 7, n).astype(float)
        clin = pd.DataFrame({"braak": br, "cerad": np.clip(np.round(br / 2 + rng.normal(0, .5, n)), 0, 3),
                             "sex": rng.integers(0, 2, n), "pmi": rng.random(n), "apoe": rng.integers(0, 3, n)},
                            index=ids)
        return dict(prot=pd.DataFrame(rng.normal(size=(n, 3)), index=ids, columns=["a", "b", "c"]),
                    clin=clin, batch=pd.Series(np.nan, index=ids), tissue=pd.Series(np.nan, index=ids))

    data = {"ROSMAP": cohort([f"R{i}" for i in range(60)]),
            "Diverse": cohort([f"R{i}" for i in range(50, 120)]),
            "Banner": cohort([f"B{i}" for i in range(40)])}
    persons, prot = harmonise.build_persons(cfg, data, "v1", log=lambda *_: None)
    assert persons.individualID.is_unique
    shared = {f"R{i}" for i in range(50, 60)}
    assert set(persons[persons.cohort == "Diverse"].individualID).isdisjoint(shared)
    assert shared <= set(persons[persons.cohort == "ROSMAP"].individualID)
    assert all(len(prot[c]) == (persons.cohort == c).sum() for c in prot)

    bad = cohort([f"X{i}" for i in range(40)])
    bad["clin"]["cerad"] = 3 - bad["clin"]["cerad"]
    with pytest.raises(AssertionError):
        harmonise.build_persons(cfg, {"Banner": bad}, "v1", log=lambda *_: None)


def test_lockbox_never_in_discovery(tmp_path):
    cfg = _cfg()
    cfg["paths"]["work"] = str(tmp_path)
    rng = np.random.default_rng(0)
    n = 300
    persons = pd.DataFrame({"cohort": "Diverse", "individualID": [f"D{i}" for i in range(n)],
                            "braak": rng.integers(1, 7, n).astype(float), "bank": pd.NA, "role": "discovery"},
                           index=[f"Diverse|D{i}" for i in range(n)])
    rec = harmonise.draw_lockbox(cfg, persons, log=lambda *_: None)
    assert abs(len(rec["ids"]) - 0.2 * n) <= 6
    assert harmonise.draw_lockbox(cfg, persons, log=lambda *_: None)["sha256"] == rec["sha256"]
    locked = harmonise.apply_lockbox(persons, rec, unlock=False)
    assert not locked.index.isin(rec["ids"]).any()
    assert (harmonise.apply_lockbox(persons, rec, unlock=True).role == "lockbox").sum() == len(rec["ids"])


def test_scale_within_median_mad():
    X = pd.DataFrame({"a": [1.0, 2, 3, 4, 100], "b": [np.nan, 1, 1, 2, 3]})
    Z = harmonise.scale_within(X)
    assert Z["a"].median() == 0 and np.isnan(Z.loc[0, "b"])


# --------------------------------------------------------------------------- Stage 6
DISCOVERY_BRAAK = {1: 54, 2: 69, 3: 128, 4: 131, 5: 153}   # Diverse minus lockbox, v1 table


def _sim_stage6(n_by_cohort, d_rho, rng, p=10, braak=None):
    """Gaussian panel; edge (0,1) partial correlation changes by d_rho across Braak 1-5."""
    cohorts, R = [], []
    for c, n in n_by_cohort.items():
        if braak:
            w = np.array(list(braak.values()), float)
            s = rng.choice(list(braak), n, p=w / w.sum()).astype(float)
        else:
            s = rng.integers(1, 6, n).astype(float)
        X = rng.normal(size=(n, p))
        rho = 0.3 + d_rho * (s - 3) / 4
        X[:, 1] = rho * X[:, 0] + np.sqrt(1 - rho ** 2) * X[:, 1]
        R.append(pd.DataFrame(X, index=[f"{c}|{i}" for i in range(n)], columns=[f"g{k}" for k in range(p)]))
        cohorts.append(pd.DataFrame({"cohort": c, "braak": s, "apoe4": rng.integers(0, 3, n).astype(float)},
                                    index=R[-1].index))
    return {c: r for c, r in zip(n_by_cohort, R)}, pd.concat(cohorts)


def test_permutation_detects_strong_change():
    cfg = _cfg()
    rng = np.random.default_rng(0)
    res, persons = _sim_stage6({"A": 600, "B": 300}, 0.4, rng)
    T = stage_tests.test_edges(res, persons, [("g0", "g1"), ("g2", "g3")], cfg, lambda e: 1,
                               n_perm=499, n_boot=100)
    assert T.loc[0, "p_perm"] < 0.01 and T.loc[0, "gamma"] > 0
    assert T.loc[1, "p_perm"] > 0.001


def test_strata_perms_stay_within_strata():
    rng = np.random.default_rng(0)
    strata = np.array(list("aaabbbbcc"))
    P = stage_tests.strata_perms(strata, 50, rng)
    assert (strata[P] == strata).all()


@pytest.mark.slow
def test_permutation_calibration():
    cfg = _cfg()
    rng = np.random.default_rng(1)
    ps = []
    for r in range(500):
        res, persons = _sim_stage6({"A": 250, "B": 120}, 0.0, rng, p=6)
        T = stage_tests.test_edges(res, persons, [("g0", "g1")], cfg, lambda e, r=r: r,
                                   n_perm=199, n_boot=0)
        ps.append(T.p_perm.iloc[0])
    ps = np.array(ps)
    jit = ps - rng.random(len(ps)) / 200          # spread grid p-values (k/200) for the KS test
    assert kstest(jit, "uniform").pvalue > 0.05
    assert 0.025 <= (ps <= 0.05).mean() <= 0.08


@pytest.mark.slow
def test_recovery_at_real_n():
    """Spec criterion: planted delta-rho = 0.3 at the real discovery n (Diverse minus lockbox,
    Braak 1-5: n = 535, real Braak mix), Bonferroni over 20 edges -> detected >= 80% of datasets."""
    cfg = _cfg()
    rng = np.random.default_rng(2)
    hits = 0
    for r in range(100):
        res, persons = _sim_stage6({"Diverse": 535}, 0.3, rng, p=6, braak=DISCOVERY_BRAAK)
        T = stage_tests.test_edges(res, persons, [("g0", "g1")], cfg, lambda e, r=r: r,
                                   n_perm=999, n_boot=0)      # min p = 0.001 < 0.05/20
        hits += T.p_perm.iloc[0] <= 0.05 / 20
    print(f"power at real discovery n: {hits / 100:.2f}")
    assert hits / 100 >= 0.8


# --------------------------------------------------------------------------- Stage 10
def test_covariance_selection_zero_pattern_and_fit():
    from chronos2.simulate import covariance_selection
    X, Th = toy(n=2000, p=8, seed=4)
    S = np.corrcoef(X, rowvar=False)
    sup = np.abs(Th) > 1e-9
    W, Om = covariance_selection(S, sup)
    assert np.abs(Om[~sup]).max() < 1e-8                 # zeros off the support
    assert np.abs(W[sup] - S[sup]).max() < 1e-6          # MLE matches S on the support
    assert np.linalg.eigvalsh(Om).min() > 0
