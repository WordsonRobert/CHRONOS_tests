# Pre-registration

`stage6_prereg.json` is written once, committed, and posted on OSF before the first confirmatory run.
`python -m chronos2.run --stage 6` refuses to run unless the current config's SHA-256 matches `config_sha256` in that file.

Template (pooled design, adopted after the Stage 10 power study; see `chronos2/README.md`):

```json
{
  "config_sha256": "<printed by any chronos2.run call: 'config <hash>'>",
  "design": "pooled",
  "primary": ["TMED10", "TMED2"],
  "secondary": [["TMED10", "TMED9"], ["AP2A1", "AP2B1"]],
  "rationale": {"TMED10--TMED2": "..."},
  "tier_primary": "T1",
  "alpha": {"primary": 0.05, "secondary": "0.05 / n_secondary"},
  "agreement": "per-cohort sign of gamma and I^2 reported; not a pass criterion",
  "lockbox": "one descriptive gamma with a bootstrap CI after unlocking; no test",
  "min_detectable_d_rho": 0.4,
  "power": "pooled discovery, real n: ~0.74 (primary) / ~0.55 (secondary, m=4) at d_rho 0.4; ~0.48 / ~0.29 at 0.3",
  "tost_delta": 0.03,
  "latent_k_rule": "parallel analysis, 95th percentile, 50 permutations, after regressing out braak and cerad_h",
  "power_source": "Stage 10 power study, 2026-11-30",
  "posted": "<OSF URL>"
}
```

The primary edge, the secondary edges (at most 3) and delta must also be copied into `config.yaml`
(`stage6.primary`, `stage6.secondary`, `stage6.tost_delta`) before the hash is taken. A confirmatory run
refuses unless exactly one primary edge is set. The positive control (MAPK14--MAPKAPK2) is always tested
and reported, outside both families.
