"""v1 reproduction: rerunning DAG1 (unchanged code, default settings) must reproduce the committed
DAG1/results/ exactly - not a correlation threshold (a 0.990 correlation once hid a dropped APOE
covariate).

Discrete outputs (orderings, every DAG, best DAG, edge lists, n, seeds, refit counts) must be
identical. Continuous outputs (B, A, scores) must agree to 1e-12: with numpy 2.5 / this BLAS the
largest difference is ~4e-14 (last-bit rounding of the matrix inverse), whereas any real change
(a dropped covariate, a different subject set) moves B by >1e-3. Exactly 0 is only reachable with
the original numpy/BLAS build, which is not recorded.

Needs the 14 per-variable CSVs in DAG1_in_proteins/DATA/ (not in git); skipped otherwise.
  fast suite : two states
  -m slow    : all 57 states
"""
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
METH = ROOT / "DAG1_in_proteins" / "DAG1" / "methodology"
COMMITTED = ROOT / "DAG1_in_proteins" / "DAG1" / "results"
DATA = ROOT / "DAG1_in_proteins" / "DATA"
HAVE_DATA = (DATA / "braaksc.csv").exists()
TOL = 1e-12
CSV_FILES = ["B_init.csv", "A_init.csv", "orderings.csv", "best_dag.csv", "best_dag_edges.csv"]
META_KEYS = ["n", "n_ROSMAP", "n_Diverse", "n_Banner", "best_dag", "best_score", "score_mean",
             "best_edges", "mean_edges", "unique_refits", "seed", "context_cols", "mean_A"]


@pytest.fixture(scope="module")
def dag1():
    if not HAVE_DATA:
        pytest.skip("DAG1_in_proteins/DATA/*.csv not present")
    sys.path.insert(0, str(METH))
    try:
        mods = {m: importlib.import_module(m) for m in ("config", "data", "run_state")}
        cfg = mods["config"]
        cfg.SAVE_REFITS = False                     # refits are not committed
        X, Z, meta = mods["data"].build_aligned()
        states = {(v, str(L)): k for v, L, k in mods["data"].list_states(Z)}
        yield dict(cfg=cfg, run_state=mods["run_state"].run_state, X=X,
                   Znum=mods["data"].z_numeric(Z), meta=meta, states=states)
    finally:
        sys.path.remove(str(METH))


def _compare(dag1, var, label, tmp_path):
    keys = dag1["states"][(var, label)]
    dag1["run_state"](var, label, keys, dag1["X"], dag1["Znum"], dag1["meta"], outroot=tmp_path)
    new, old = tmp_path / var / label, COMMITTED / var / label
    diffs = {}
    for f in CSV_FILES:
        a, b = pd.read_csv(new / f), pd.read_csv(old / f)
        assert list(a.columns) == list(b.columns), f"{f}: columns differ"
        assert a.shape == b.shape, f"{f}: shape {a.shape} vs {b.shape}"
        num = a.select_dtypes("number").columns
        oth = [c for c in a.columns if c not in num]
        assert a[oth].equals(b[oth]), f"{f}: non-numeric cells differ"
        diffs[f] = float(np.nanmax(np.abs(a[num].values - b[num].values))) if len(num) else 0.0
        assert np.array_equal(np.isnan(a[num].values.astype(float)), np.isnan(b[num].values.astype(float)))
    za, zb = np.load(new / "dags.npz"), np.load(old / "dags.npz")
    assert np.array_equal(za["G"], zb["G"]), "dags.npz: DAGs differ"
    diffs["dags.npz:scores"] = float(np.abs(za["scores"] - zb["scores"]).max())
    ma, mb = json.loads((new / "meta.json").read_text()), json.loads((old / "meta.json").read_text())
    for k in META_KEYS:
        same = abs(ma[k] - mb[k]) <= 1e-4 if isinstance(ma[k], float) else ma[k] == mb[k]
        assert same, f"meta.json {k}: {ma[k]} vs {mb[k]}"   # floats are rounded to 4 dp in meta.json
    assert max(diffs.values()) <= TOL, f"max |diff| per file: {diffs}"


@pytest.mark.parametrize("var,label", [("braaksc", "1"), ("sex", "male")])
def test_dag1_reproduces_exactly(dag1, var, label, tmp_path):
    _compare(dag1, var, label, tmp_path)


@pytest.mark.slow
def test_dag1_all_states_reproduce_exactly(dag1, tmp_path):
    bad = []
    for (var, label) in dag1["states"]:
        if not (COMMITTED / var / label / "meta.json").exists():
            continue
        if json.loads((COMMITTED / var / label / "meta.json").read_text()).get("status") != "ok":
            continue
        try:
            _compare(dag1, var, label, tmp_path)
        except AssertionError as e:
            bad.append(f"{var}={label}: {str(e)[:200]}")
    assert not bad, "\n".join(bad)
