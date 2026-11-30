# results/

| Path | Content |
|---|---|
| `exp2/result_r2.json`, `exp2/report_r2.md` | Everything the frozen analysis of Experiment 2 wrote: gates, effect sizes, coverage changes, all detectors and sequential checks, hypotheses and rows, mechanism, forks. This includes the analyses that were fixed before Experiment 2 but are not used in the article. `report_r2.md` is the human-readable report. The 17 trajectory names are replaced by `T01` to `T17` |
| `exp2/run_config_*.json`, `exp2/R2_OUTPUT_MANIFEST_anonymised.json` | Seed lists of the simulation; SHA-256 of every output file (see `docs/freeze_and_hashes.md`) |
| `exp2/posthoc_20261128/` | Post hoc analyses made after the results were seen: excess flagged shares (`excess_flags.json`), bank of cumulative monitors (`bank_flags.json`, with `bank_spec.txt` written before any fault world was read), innovation-gate shares, the report |
| `exp2/posthoc_20261130/` | Post hoc analyses made for version 14 of the article: twin flag rate, excess under four R settings, one-sided check, velocity intervals, coverage levels (`posthoc_v14.json`, report). Nothing split by noise day is included |
| `exp2/per_drive_concentration.txt` | Concentration of the NIS shift at Q ratio 0.3 and 0.1 over the 17 trajectories (summaries that do not name a trajectory) |
| `exp1/` | Reports and tables of Experiment 1 and its follow-up analyses (`docs/experiment1_tables.md`) |
| `c5_second_filter/` | Second-filter check, stage 1 |
| `recomputed/` | Written by `scripts/recompute_exp2.py` (not tracked) |
