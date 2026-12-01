# chronos2 results (branch `gautam`)

Aggregate outputs only. No person-level rows, no individual IDs: every file here was checked against all
person and lockbox IDs before commit. Person-level files (`work/`: persons, proteins, residuals,
`lockbox.json`) are never committed. Each parquet has a `.meta.json` sidecar with the git commit, config hash
and input SHA-256s.

| Folder / file | What it is |
|---|---|
| `edges_T0.parquet`, `mnar_T0.parquet` | Stage 4 on real data (log2 CSV bridge, T0): partial correlations per cohort, DerSimonian–Laird meta, BH-FDR, CPSS; MNAR sensitivity. The simulator's truth is built from `edges_T0`. |
| `stage1_*`, `stage3_designs.json` | Stage 1 missingness and summary; Stage 3 tier designs. |
| `compare_exprz/` | The same Stage 4 outputs computed on `aligned_XZ.csv` (expr_z), kept to compare with log2. |
| `exploratory_real_data_stage6_pre_prereg/` | **The three exploratory Stage 6 runs on real data, run before any pre-registration.** See below. |
| `superseded_sims/` | The first pilot, power and blind-spot simulations. **Do not use their numbers** (see below). |
| `logs/` | Console logs of the Stage 4 runs and the superseded simulations. |
| `../sim_runs/<UTC time>_<commit>/` | Every simulator run since 2026-12-01, each with its config, `run.json` and log. |

## Exploratory Stage 6 on real data, before pre-registration (disclosure)

These were run on 2026-11-30, before Stage 6 was gated behind a committed pre-registration. All three were
exploratory; none touched the Diverse lockbox (`unlock: False`). Nothing passed.

| Run (UTC) | Data | Design | Edges | File |
|---|---|---|---|---|
| 13:14 | `aligned_XZ.csv` (expr_z) | Diverse discovery (n 535 in Braak 1–5); replication in Banner 190 and ROSMAP 400 | TMED10–TMED2, TMED10–TMED9, MAPK14–MAPKAPK2 | `run1_…_exprz_diverse_discovery.parquet` |
| 13:48 | log2 CSVs | same | same | `run2_…_log2_replication_by_cohort.parquet` (the discovery table was overwritten by run 3; values are in the table below) |
| 17:04 | log2 CSVs | pooled discovery across Diverse, ROSMAP and Banner (1,090 in Braak 1–5) | above + AP2A1–AP2B1 | `run3_…_log2_pooled*.parquet` |

Run 2 discovery, as printed (Diverse, n = 535): MAPK14–MAPKAPK2 γ 0.000, p 1.00; TMED10–TMED2 γ 0.040,
p 0.234; TMED10–TMED9 γ 0.009, p 0.838.

**After** runs 1–2 the Stage 6 design changed: Diverse-only discovery with replication as a gate became pooled
discovery, with 1 primary + ≤ 3 secondary edges and replication reported rather than required. The
pre-registration template's example edges are the edges tested here. The design change was motivated by
simulation (it raised power about 2.5×), but it came after real results had been seen. Any pre-registration
must list these runs and choose its edges on biology, not on these outputs.

## Superseded simulations

`superseded_sims/` (the 2026-11-30 pilot, power study and first blind-spot smoke test) used:

* a per-dataset diagonal load to keep Ω(s) positive definite. It let planted changes reach Δρ = 0.4, but
  inflated marginal correlations and false "stable" edges;
* decoy proteins that could sit on planted stage-varying edges, including the hub LRP1;
* (blind-spot run only) graphical-lasso fits that did not converge.

Their "minimum detectable change = 0.4" must not be cited. The replacement is the MDC power study in
`../sim_runs/`.

## MDC power study (Stage 6 pooled discovery), 2026-11-30, commit 284f67b

Two runs of 1,500 simulated datasets each (T1, real n and missingness, 999 permutations), 0 datasets rejected:

* `../sim_runs/20261130T195018Z_284f67b/`: **main** run, real truth.
* `../sim_runs/20261130T202712Z_284f67b/`: **sensitivity** run, truth correlation shrunk 0.3 toward I.

Each dataset plants 1–2 stage-varying edges (hub edge with probability 0.5) with nominal Δρ ~ U(0, 0.4). In 15% of
datasets every planted change is 0. Detection is modelled as `det ~ cr(achieved Δρ, df 4) + hub + |ρ0| +
missingness` (logistic). CIs come from 1,000 bootstraps over whole datasets. "> x" means the 80% point lies
beyond the largest Δρ simulated.

| | Main: MDC (95% CI) | Shrink 0.3: MDC (95% CI) |
|---|---|---|
| Primary α 0.05, non-hub | **0.375** (0.348, > 0.397) | > 0.400 (0.375, > 0.400) |
| Primary α 0.05, hub | **0.370** (0.343, > 0.397) | 0.398 (0.368, > 0.400) |
| Secondary α 0.05/3 | not reached by 0.4 (power 0.40–0.41 at Δρ 0.3) | not reached (0.39–0.43 at 0.3) |

* **Power at α 0.05 (main, non-hub):** 0.07 at Δρ 0.05; 0.11 at 0.1; 0.27 at 0.2; 0.59 at 0.3. The empirical
  detection rate in the 0.35–0.4 bin is 0.87 (n 45). The shrink run gives almost the same curve, so the MDC
  does not come from the near-singular truth.
* **False-positive rate:**
  * Main run: 0.048 for null and zero-change edges (n 6,384) and 0.052 for decoys (n 3,000) at α 0.05;
    0.015 and 0.016 at 0.05/3.
  * Shrink run: 0.052 and 0.049 at α 0.05.
* **How much change each edge can carry (real truth).** Each true edge alone was tested against the
  positive-definiteness margin and the correlation ceiling.
  * Maximum achievable Δρ, quantiles 10/25/50/75/90: 0.09/0.17/0.29/0.56/0.84.
  * Only 37% of edges can carry Δρ ≥ 0.4, and 49% can carry ≥ 0.3.
  * As a result, the planted changes achieved a mean Δρ of 0.116 against a nominal 0.171.
* **Hub status** has no material effect.
* **The spline coefficients cannot be interpreted.** The spline basis includes the intercept, so the
  intercept and spline coefficients are not identified (the secondary-α intercept in the main run is
  meaningless). The predicted power curves and the hub/|ρ0|/missingness terms are unaffected.

**Conclusion.** Pooled discovery detects a Braak-linear change in partial correlation of about Δρ 0.37 per
1–5 Braak span with 80% power at α 0.05. The CI's upper end is censored at the simulated maximum of 0.4.
Secondary edges at α 0.05/3 do not reach 80% power within Δρ ≤ 0.4. The superseded "0.4" was roughly right in
size but was produced by an artefact (the diagonal load); this study replaces it.

## 20-point pilot rerun, 2026-11-30, commit e286412

`../sim_runs/20261130T211303Z_e286412/`. 20 design points × 30 reps = 600 datasets, both tiers, CPSS at 50
complementary pairs, 999 permutations. Nominal Δρ is {0, 0.1, …, 0.4} × n {1×, 2×} × latent {off, on}, with 8
planted edges per dataset. 0 datasets were rejected, and 0 of 390,438 graphical-lasso fits had convergence
warnings. Stage 6 is scored under both the original Diverse-only design and the adopted pooled design.

* **Planted changes are mostly shrunk.** With 8 planted edges, the positive-definiteness margin shrinks most of
  them: the mean achieved Δρ is 0.07–0.13 at every nominal value from 0.1 to 0.4, and 27% are shrunk to 0.
  Read Stage 6 power against the *achieved* Δρ.
* **Pooled Stage 6, primary α 0.05** (T1, no latent factors), power by achieved Δρ:

  | n | 0–0.05 | 0.05–0.1 | 0.1–0.2 | 0.2–0.3 | > 0.3 |
  |---|---|---|---|---|---|
  | 1× (real) | 0.06 | 0.10 | 0.18 | 0.38 | 0.73 |
  | 2× | 0.03 | 0.14 | 0.44 | 0.84 | 0.94 |

  This agrees with the MDC study (Δρ about 0.37 for 80% power at the real n). At twice the n it is about 0.2–0.25.
* **Stage 6 false-positive rate** (edges with no planted change; about 2,800 per tier × latent):
  * pooled, α 0.05: 0.047–0.053; α 0.05/3: 0.017–0.019;
  * Diverse-only, nominal α 0.05: 0.044–0.058;
  * calibrated with and without latent factors.
* **Stage 4 BH-FDR edge selection does not control the FDR.** The mean false-discovery proportion (FDP) is
  above the 0.05 target everywhere:

  | | No latent factors, n 1× | No latent factors, n 2× | Latent factors on, n 1× | Latent factors on, n 2× |
  |---|---|---|---|---|
  | T1 | 0.10 | 0.18 | 0.36 | 0.57 |
  | T0 | 0.24 | 0.33 | 0.44 | 0.62 |

  The FDP grows with n, which points to small non-zero partial correlations between non-edges in the generated
  data, not to a p-value calibration fault. Unmodelled latent factors make it much worse. The likely sources
  are the copula map to the real marginals and, in T0, the covariates. **Open; diagnose before the full sweep.**
* **CPSS stable edges (π ≥ 0.9):**
  * T1, no latent factors: about 25–34 stable edges per dataset, of which 2.2–4.2 are false; precision about 0.88–0.91.
  * With latent factors: 4.0–7.7 false.
  * The Meinshausen–Bühlmann bound at q 50, threshold 0.9 and 2,556 pairs is about 1.2, so the bound is
    exceeded by 2–3×. The mean CI coverage of unchanged edges is 0.95 at T1 without latent factors and 0.83–0.89 with them.

## Stage 4 FDR overshoot: diagnosis (2026-12-01)

`diagnostics/fdr_ablation.py` → `diagnostics/fdr_ablation.csv`. Run at commit 203d0a0 with no planted stage
change and no latent factors, 30 datasets per cell, the same random draws in every condition. Each condition
switches parts of the generator off. FDP is the mean false-discovery proportion of BH-FDR selection, target 0.05.

| Condition | T0 1× | T0 2× | T1 1× | T1 2× |
|---|---|---|---|---|
| full generator | 0.239 | 0.328 | 0.094 | 0.171 |
| no decoy composition loading | **0.044** | **0.047** | **0.047** | **0.046** |
| no copula (Gaussian marginals) | 0.235 | 0.321 | 0.093 | 0.169 |
| no real missingness | 0.245 | 0.329 | 0.095 | 0.173 |
| no decoy loading, no copula | 0.037 | 0.031 | 0.035 | 0.033 |
| Gaussian only (all three off) | 0.033 | 0.028 | 0.033 | 0.029 |

* **The cause is the decoy composition variable.** The generator adds `0.6 u` to the 10 decoy proteins, which is
  a shared hidden factor that the truth graph leaves out. In the full generator, 27–51 of the 32–59 false edges
  at T0 touch a decoy protein, and 7–19 of the 11–25 at T1. The remaining false edges (about 4–8) are the same
  as without the loading. T1 adjusts for a noisy proxy of `u` and removes about 75% of these edges; what is
  left grows with n.
* **Stage 4 inference is calibrated when the data match the model.** Without the loading, FDP is 0.044–0.047,
  and the share of true non-edges with p < 0.05 is 0.040. Neither the copula map to the real marginals nor the
  missingness matters.
* **Interpretation.** This is not a fault in Stage 4. The simulated truth is missing the dependence the
  generator itself creates. The same holds for the latent-factor cells (FDP 0.36–0.62). Both are real blind
  spots: an unmeasured composition or confounding factor creates edges that a GGM will find, and the FDR
  cut-off cannot protect against it.
