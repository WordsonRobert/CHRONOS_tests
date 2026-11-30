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
