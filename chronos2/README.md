# CHRONOS v2

The pooled, composition-adjusted partial-correlation pipeline from *CHRONOS v2: implementation spec*.
DAG1 is left unchanged.

## Setup

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv -r chronos2/requirements.txt
.venv/Scripts/python -m pytest chronos2/tests -q              # fast unit tests
.venv/Scripts/python -m pytest chronos2/tests -q -m slow -s   # calibration + recovery (~1 min)
```

## Run

Put the raw AMP-AD matrices and metadata (the file names are in `chronos_regions.RECIPES`) in `DATA_raw/`.
That folder is git-ignored. Then:

```bash
python -m chronos2.run --stage 1                 # load, harmonise, shared donors, lockbox, missingness
python -m chronos2.run --stage 3                 # cell-type / myelin / latent scores, tier residuals T0-T2
python -m chronos2.run --stage 4 --tier T1 --mnar
python -m chronos2.run --stage 6 --tier T1       # pooled design; refuses without a matching pre-registration
python -m chronos2.run --stage 6 --exploratory --edges A--B C--D   # first edge = primary, rest = secondary (<= 3)
```

To smoke-test without the raw data, run `--stage 1 --source v1`. This reads the committed 80-protein
`aligned_XZ.csv`. That table has no age, batch or rest-of-proteome, so only a reduced T0
(sex, PMI, APOE4) can be built, and T1/T2 are skipped.

## Where things go

| | |
|---|---|
| `work/` | person-level Parquet: `persons`, `prot_<cohort>`, `adj_<cohort>`, `res_<tier>_<cohort>`, `lockbox.json`. Git-ignored. |
| `chronos2_results/` | Aggregate outputs only: `edges_<tier>`, `mnar_<tier>`, `stage6_*`, QC tables. Each output carries the git commit, the config SHA-256 and input SHA-256s, both in the Parquet schema and in a `.meta.json` sidecar. |

## Status against the spec

| Spec item | State |
|---|---|
| Stage 1 loaders (`io.py`) | Done: fewest-missing duplicate symbols, tissue check, full proteome. Not yet run on raw files; the raw clinical column names marked `VERIFY` in `config.yaml` still need checking. |
| Stage 2 (`harmonise.py`) | Done: shared donors, cerad direction assert, median/MAD scaling, hashed lockbox. |
| Missingness (`missing.py`) | Done: 35% filter, pairwise-complete PD covariance with n_ij, MinProb + Rubin. |
| Stage 3 (`adjust.py`) | Done: new marker lists, QC, parallel analysis after regressing out Braak and cerad_h, tiers. Needs the raw proteome. |
| Stage 4 (`ggm.py`, `meta.py`) | Done: exact partial ρ, Fisher SE, bootstrap CI, DerSimonian–Laird, BH, CPSS. |
| Stage 5 joint graphical lasso | Not started |
| Stage 6 (`stage_tests.py`, `run.py`) | Done, with two deviations (below): the permutation scheme, and the pooled primary/secondary design. The exploratory panel-wide scan and random-set null are not started. |
| Stages 7–8 | Not started |
| Stage 10 simulation (`simulate.py`) | Pilot done (20 design points × 30 reps, results below). Full sweep not started. |
| log2 CSV bridge (`--source csv`) | Done. Uses `expr_raw_log2` from the 14 DAG1 CSVs; per-cohort ρ identical to the expr_z bridge (`tests/test_csv_bridge.py`). |
| v1 reproduction test (`tests/test_v1_repro.py`) | Passes on all 57 states. Discrete outputs are identical; B, A and scores agree to 1e-12 (largest difference 4e-14, from numpy/BLAS rounding). Needs the DATA CSVs, which are git-ignored. |

### Deviations from the spec

* **Stage 6 permutation scheme.** The spec says "Freedman–Lane permutations of s". Freedman–Lane permutes each
  direction's reduced-model residuals separately. The averaged symmetric t then has a null that is too narrow:
  the false-positive rate was 0.16 at α = 0.05. v2 instead permutes Braak within cohort × APOE4 strata and
  uses the same permuted s for both directions. Before that, Braak's linear main effect is removed from e_i and e_j.
  Measured calibration: KS p > 0.05 on 500 null datasets, false-positive rate 0.055.
* **CPSS.** Graphical lasso is capped at 30 coordinate-descent iterations (`cpss.glasso_max_iter`). On real
  half-samples the selected support equals a 2,000-iteration fit, at about 1/10 of the cost. α is bisected
  until exactly `q_sel` edges are selected. If the path jumps past `q_sel`, the top `q_sel` by |Θ| are kept.
* **Meta-analysis SE.** Per cohort, max(analytic Fisher SE, robust bootstrap SD of z = IQR / 1.349). The spec
  calls the analytic SE optimistic. At T0 the bootstrap SE is about 1.4–1.7× the analytic one.
* **PD repair.** Clipping eigenvalues at 1e-6 × max, as in the spec's `pairwise_cov`, left some bootstrap draws
  near-singular. Their partial correlations hit ±1, and the bootstrap SDs came out at 0.9–1.7. v2 instead shrinks
  the matrix toward its diagonal by the smallest weight that lifts the smallest eigenvalue to 1% of the mean
  eigenvalue. The full-data matrices of all three cohorts need no shrinkage (s = 0).

* **Stage 6 design.** The spec discovers in Diverse, replicates in Banner + ROSMAP, and tests up to 20 edges.
  The Stage 10 power study found that design catches a true Δρ = 0.4 only ~11% of the time. v2 now discovers on
  all cohorts pooled (lockbox excluded), with 1 primary edge at α = 0.05 and ≤ 3 secondary edges at
  0.05 / n_secondary. Per-cohort sign agreement and I² are reported but are not a pass criterion. The lockbox
  gives a descriptive γ with a bootstrap CI only. The cost is that there is no independent replication test.

### Open finding: Stage 6 power

`test_recovery_at_real_n` fails on purpose. At the real discovery n (Diverse minus lockbox, Braak 1–5:
535 people), a planted Δρ = 0.3 is detected in only **24%** of datasets at the Bonferroni α for 20 edges.
The spec's bar is 80%. This is the question the Stage 10 pilot was meant to answer before pre-registration.

## Stage 10 pilot (plasmode)

`python -m chronos2.simulate --pilot --jobs 10 --reps 30` → `chronos2_results/sim_pilot_{raw,static,stage6}.parquet`.

World: Ω fitted on Diverse (lockbox excluded) by covariance selection on the 150 T0 FDR edges of the 72-protein
common panel; data copula-mapped to the real marginals with the real missingness masks. 8 changed edges per dataset
(half on the LRP1 hub), Δρ exact via a diagonal load. A decoy protein whose variance grows with stage, and
optionally 2 latent factors (loading 0.3). Grid: Δρ {0,.1,.2,.3,.4} × n {1×, 2×} × latent {off, on}.

Deviations from the spec's simulator: truth = the FDR edge set (the CPSS set had only 5 edges), and the stage
change is planted by a diagonal load rather than by editing Ω entries (which shrank the planted Δ to ~13%).

**Stage 6, discovery pass rate (α = 0.05/20), T1:**

| | Δρ 0.2 | 0.3 | 0.4 |
|---|---|---|---|
| non-hub, real n | 0.01 | 0.11 | 0.24 |
| non-hub, 2× n | 0.12 | 0.31 | 0.69 |
| hub, real n | 0.02 | 0.02 | 0.16 |
| hub, 2× n | 0.05 | 0.14 | 0.26 |

* Null and decoy edges: pass rate ≤ 0.02 everywhere, replication pass 0. The test is calibrated; the decoy
  (stage-dependent variance) does not fool it at T0 or T1.
* Power is the problem. Nothing reaches the 80% bar; at the real n even Δρ = 0.4 gives ~24%. Hub edges
  (a protein with many neighbours) are about half as detectable. Latent factors barely change Stage 6 power.
* T0 vs T1 makes no difference to Stage 6 here.

**Stage 4 static network (mean over Δρ):**

| | precision | recall | coverage |
|---|---|---|---|
| T0, real n | 0.82 | 0.65 | 0.94 |
| T1, real n | 0.91 | 0.65 | 0.95 |
| T0, real n, latent | 0.59 | 0.65 | 0.89 |
| T1, real n, latent | 0.65 | 0.65 | 0.89 |
| T1, 2× n, latent | 0.44 | 0.78 | 0.83 |

* With no hidden factors, T1 halves the false-discovery proportion (0.18 → 0.09).
* With 2 hidden factors, FDP rises to 0.35–0.56 and T1 removes little of it. More data makes it worse
  (more spurious edges become significant). CI coverage drops below 0.95 to 0.83–0.89.

**Implications before pre-registration:** (1) the Stage 6 test as specified is underpowered at the real n for
Δρ ≤ 0.3, so either pre-register fewer edges (a smaller Bonferroni family), pool discovery across cohorts, or
state the minimum detectable Δρ (~0.4 at 2× n) honestly; (2) the latent-factor adjustment needs the raw
proteome to be useful; on the 72-protein panel it removes little of the factors' effect (likely too few proteins to estimate them).

## Stage 6 power: fewer edges + pooled discovery

`python -m chronos2.simulate --power --jobs 10 --reps 30` → `chronos2_results/sim_power_{raw,stage6}.parquet`.
Real n, T1, 8 changed edges per dataset (4 hub, 4 non-hub), 30 reps × Δρ {0,…,0.4} × latent {off,on}.
Compared at Bonferroni family sizes m = 20, 8, 4, 1 (α = 0.05/m):

* **Diverse-only:** discover in Diverse, then replicate in Banner + ROSMAP. This is the current design.
* **Pooled:** discover in all three cohorts (common γ, cohort-specific a_c and b_c, permutation within
  cohort × APOE4), then confirm in a held-out 20% of Diverse (lockbox-like).
* **Pooled, discovery only:** no confirmation step.

Pass rate, non-hub edges, no latent factors:

| | Δρ 0.2 | 0.3 | 0.4 |
|---|---|---|---|
| Diverse-only + replication, m = 20 | 0.00 | 0.02 | 0.11 |
| Diverse-only + replication, m = 4 | 0.01 | 0.09 | 0.23 |
| Pooled + 20% confirmation, m = 4 | 0.01 | 0.03 | 0.11 |
| Pooled, discovery only, m = 20 | 0.03 | 0.16 | 0.36 |
| Pooled, discovery only, m = 8 | 0.07 | 0.23 | 0.48 |
| Pooled, discovery only, m = 4 | 0.10 | 0.29 | 0.55 |
| Pooled, discovery only, m = 1 | 0.28 | 0.48 | 0.74 |

Hub edges come out a little lower (m = 4, Δρ 0.4: 0.51). Latent factors change little.

* **False positives are controlled:** null and decoy pass rates at α = 0.05/m are ≤ 0.02 for m ≥ 4. At m = 1
  they sit at about 0.05, as expected.
* **Pooling helps:** at the same m it raises discovery power about 2.5× over Diverse-only.
* **The 20% lockbox can't confirm:** it agrees with a true Δρ = 0.4 only 9–13% of the time, against a 5% null
  rate. Adding it as a gate wipes out most of what pooling gains.
* **Replication in Banner + ROSMAP holds up:** it agrees about 43% of the time at Δρ 0.4.
* **Nothing reaches 80%.** The best realistic option, pooled discovery with ≤ 4 pre-registered edges, gives
  about 55% power at Δρ 0.4 and about 30% at Δρ 0.3. A single pre-registered primary edge reaches about 74% at 0.4.

**Adopted** (`stage6.design: pooled` in `config.yaml`; the old design is still available as `diverse_replication`):
* 1 primary edge plus ≤ 3 secondary edges, discovered on the pooled non-lockbox data.
* Replication becomes a consistency check, not a gate: the sign of γ in each cohort, and I² reported.
* The lockbox is kept for a single descriptive estimate of γ, not for a significance test.
* State the minimum detectable effect: Δρ ≈ 0.4 per Braak range, with 50–75% power.

## Simulator and CPSS changes (2026-12-01)

* **CPSS.** α is chosen once per dataset on the full data (target `cpss.q_sel` = 50 edges) and reused on every
  half-sample. Every `graphical_lasso` call uses `max_iter=200`, `tol=1e-3` and `enet_tol=1e-6`.
  * With sklearn's default inner tolerance (1e-4), the outer loop cycled without converging near α ≈ 0.55–0.65
    (up to 15 of 30 fits failed per point).
  * With 1e-6, the smoke test had 0 convergence warnings in 263 fits.
  * cd and lars agree on 98 of 99 fits across 3 design points; the one difference is a single edge.
  * Each fit's convergence warnings are logged.
* **Decoy rule** (`simulate.decoy` in config.yaml). Decoy proteins are drawn only from proteins that are not an
  endpoint of any planted static or stage-varying edge, hubs included. With the current 150-edge truth, only
  3 proteins qualify (ECE1, SEC23B, SEC24A), so the decoy loads on 3 proteins, not 10. The shortfall is logged.
* **Outputs.** Every simulator run writes to `sim_runs/<UTC timestamp>_<git short hash>/`, with `config.yaml`,
  `run.json` (argv, commit, dirty flag, config hash) and `run.log` beside the parquet files. Nothing is
  overwritten. The hash is the repo HEAD; chronos2 itself is not committed yet, so it does not pin the code.

### Decoy rule, PD margin and correlation ceiling (2026-12-01, revised)

* **Decoys.** 10 proteins, drawn with a fixed seed: never the hub (LRP1) and never an endpoint of a planted
  stage-varying edge. Proteins with static edges are eligible; 9 of the 10 have them. Stage changes are
  planted only on edges that avoid the decoys (asserted). Planting order is randomised, so hub edges get no
  priority.
* **PD margin.** The base Ω is unchanged; the per-dataset diagonal load is gone. Every Ω(s), s = 1..5, must keep
  λmin ≥ 0.25 × λmin(base Ω). A planted change that would break this is shrunk for that edge, and the achieved
  Δρ is logged.
* **Correlation ceiling.** Planted changes are also shrunk so no population marginal |r| exceeds
  max(0.95, base r + 0.01). The +0.01 exists because AP2A1–AP2B1 is already at r = 0.9499 in the real Diverse
  data. A dataset whose sample |r| exceeds the ceiling by more than 0.02 is rejected.
* **Smoke test** (`sim_runs/20261130T192033Z_829ff93`):
  * 0 convergence warnings in 298 fits, and 0 rejected datasets.
  * bs_base has 3 false stable edges out of 25 (8 out of 21 before), with α 0.66 / 0.68 / 0.61.
* **Consequence: large stage changes don't fit this truth.** The base Ω (from the real Diverse correlations) has
  λmin = 0.062, 2.2% of its mean diagonal. With 8 edges planted at a nominal Δρ of 0.4, 7 of 8 get shrunk;
  achieved Δρ averages 0.12–0.14 (median about 0.01–0.05). The earlier pilot and power study reached Δρ = 0.4
  only through the per-dataset diagonal load, which also inflated marginal correlations. Their
  minimum-detectable-change figure of 0.4 should not be used.

## Minimum-detectable-change (MDC) power study

```bash
python -m chronos2.simulate --mdc --jobs 10                                  # main run, real truth
python -m chronos2.simulate --mdc --jobs 10 --truth-shrink 0.3 --label "sensitivity: truth shrunk 0.3"
python -m chronos2.mdc sim_runs/<run>/                                       # fit + bootstrap -> mdc_summary.json
```

* **Datasets.** Each dataset (T1, scenario base, real n) plants 1–2 stage-varying edges. Each planted edge is
  a hub (LRP1) edge with probability 0.5, and its nominal Δρ is drawn from Uniform(0, 0.4). In 15% of
  datasets every planted change is set to 0. The PD margin and correlation ceiling then decide the achieved
  Δρ, which is logged per edge.
* **What is tested.** Pooled-discovery Stage 6 on the planted edges, 4 static null edges and 2 decoy pairs.
* **Model.** Detection (p ≤ α) ~ natural cubic spline(achieved Δρ, df 4) + hub + |baseline ρ| + missingness,
  fitted separately for α = 0.05 (primary) and α = 0.05/3 (secondary).
* **MDC.** The smallest achieved Δρ with predicted power ≥ 0.8, for non-hub and hub edges, with a 95%
  bootstrap CI that resamples whole datasets. If the curve never reaches 0.8, the MDC is reported as censored.
* **Edge capacity.** `edge_max_d_rho.parquet` gives the largest Δρ each of the 150 truth edges can carry when
  planted alone (cap 1.0).
