# Experiment 1: complete tables and records

Experiment 1 is the exploratory run on the same 17 trajectories; Experiment 2 repeated it with new random realizations. The per-run result files of Experiment 1 are per-run derived data and are not released (`results.jsonl`; hashed in the freeze manifest of Experiment 2, see
`docs/freeze_and_hashes.md`). What is released are the machine-generated reports and tables, listed here. All of them were written by the analysis programs in `scripts/`; the
manuscript's own Experiment 1 numbers are in these files and in Online Resource 1, Section S6.

The programs were written for the original directory layout (`runs/<name>/`); in this repository the same directories are `results/exp1/<name>/` (see `docs/legacy_layout.md`).

| Directory | Content | Program |
|---|---|---|
| `results/exp1/c2_formal_20261025/report_auto.md` | Full tables of Experiment 1 (main condition and controls): fault-free baseline against the pipeline-check band, detector thresholds, all 38 levels for calibrated, enlarged and retuned R, innovation gate on and off, the 20 harm hypotheses, the paired contrast of classes, failed-initialization counts, variance components, day-scale effect (noise days numbered, no dates) | `scripts/c2_analyze.py` |
| `results/exp1/c2_supp_20261030/supp.md` | Supplementary exploratory analyses (post hoc): IMU gaps with integral-preserving resampling, other detectors, thresholds within a noise day, irregular IMU time stamps | `scripts/c2_supp.py`, `scripts/c2_supp_analyze.py` |
| `results/exp1/c2_velnis_20261031/` | Velocity-innovation analysis (post hoc): `velnis.md`, `tables/` | `scripts/c2_velnis*.py` |
| `results/exp1/c2_detectors_20261031/` | Other detectors at full scale (post hoc): `detectors.md`, `tables/power_all.csv` | `scripts/c2_detectors*.py` |
| `results/exp1/c2_crossed_20261118/` | Seeds as a crossed factor and other intervals recomputed with drive-by-seed resampling (post hoc); in Traditional Chinese with English table labels; English translations in `report.en.md` and `intervals_report.en.md` | `scripts/c2_crossed_se.py`, `scripts/c2_crossed_intervals.py` |
| `results/exp1/taxonomy_sens_20261031/`, `taxonomy_sens_20261118/` | Cut-off sensitivity of the classification of levels (post hoc); the second uses unrounded inputs | `scripts/taxonomy_sensitivity.py`, `scripts/taxonomy_sens_unrounded.py` |
| `results/c5_second_filter/c5_stage1_20261107/` | Second-filter check (variant without Doppler velocity updates), stage 1: report and result file; invalid by its own criterion (Online Resource 1, S6.3) | `scripts/c5_analyze.py` |
| `runs/r_est_20261024/R_table.csv` | The measurement-noise table R estimated from the 2020 development residuals, per phone model (frozen input of both experiments). Kept at its original path because the frozen code reads it there | `scripts/r_*.py` (not shipped; needs the competition data) |

Where a table of Experiment 1 appears in the manuscript, it is the same number as in the file. Records of the validity gates of Experiment 1: `docs/validity_gates.md`.
