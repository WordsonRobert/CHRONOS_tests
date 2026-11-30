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
