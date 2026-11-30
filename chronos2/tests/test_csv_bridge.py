"""The log2 CSV bridge must describe exactly the same people and covariates as the committed
expr_z table, and its log2 values must z-score (within cohort, per protein) back to expr_z."""
import numpy as np
import pandas as pd
import pytest

from chronos2 import config as C, harmonise, io

CFG = C.load()
HAVE = (C.path(CFG, "csv_dir") / "braaksc.csv").exists() and C.path(CFG, "v1_table").exists()
pytestmark = pytest.mark.skipif(not HAVE, reason="DATA CSVs or aligned_XZ.csv not present")
quiet = lambda *_: None


@pytest.fixture(scope="module")
def both():
    csv = io.load_csv_bridge(CFG, quiet)
    v1 = io.load_v1_bridge(CFG, quiet)
    return csv, v1, harmonise.build_persons(CFG, csv, "bridge", quiet), \
        harmonise.build_persons(CFG, v1, "bridge", quiet)


def test_same_people_and_covariates(both):
    _, _, (pc, _), (pv, _) = both
    assert set(pc.index) == set(pv.index)
    pv = pv.loc[pc.index]
    for col in ["braak", "cerad_h", "sex", "apoe4"]:
        a, b = pc[col].astype(float), pv[col].astype(float)
        assert ((a == b) | (a.isna() & b.isna())).all(), col
    assert np.allclose(pc.pmi.astype(float), pv.pmi.astype(float), equal_nan=True)


def test_log2_zscores_back_to_expr_z(both):
    csv, v1, _, _ = both
    for c in csv:
        X, Z = csv[c]["prot"], v1[c]["prot"].loc[csv[c]["prot"].index]
        assert (X.isna() == Z.isna()).all().all(), f"{c}: missingness differs"
        Zc = (X - X.mean()) / X.std(ddof=0)          # expr_z used the population SD
        assert np.nanmax(np.abs(Zc.values - Z.values)) < 1e-6, c
