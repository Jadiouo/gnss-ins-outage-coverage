# coast: code for a synthetic fault-injection study of GNSS/INS outage coverage

Code, the frozen design of one analysis, and aggregate results behind the paper

> Hao-Ting Ho, *What a GNSS Position-Innovation Check Cannot See During Outages: A Synthetic Fault-Injection Study.*

Status: pre-publication snapshot that accompanies the journal submission of the manuscript. Citation details will be added when the paper is public. Table, figure and section numbers below follow the current draft (Tables 1 to 4, Figs. 1 to 5, Online Resource 1 Sections A to Q).

The experiments behind the paper: C2 (synthetic fault injection on the GSDC 2020 development drives) with its follow-up analyses (classification and its cut-off sensitivity, crossed seed factor, velocity-innovation statistic, other detectors, supplementary runs), and C5 (second-filter check).

Some modules are shared with another study that has not been published. That study's design documents and results are not part of this snapshot.

## What is, and is not, in this repository

In: the `coast` package (`src/coast`), the analysis scripts (`scripts/`), unit tests (`tests/`), the frozen C5 design with its freeze manifest (`research/phase3/stage5/`), the figure scripts (`figures/`), the number ledger that maps every number of the paper to its source (`docs/claims_ledger_A.md`), and the aggregate result tables and reports that the paper reports (`runs/`).

Not in (by design): any competition data, any per-epoch, per-trace or per-run derived data (`*.npz`, `*.jsonl`, per-run result files, `c5_regress_ref.json`), Kaggle kernel outputs and logs, the manuscript and its supplement, review and process records.

The C5 design document under `research/` is written in Traditional Chinese. Several reports under `runs/` (`report_auto.md`, the two reports of `runs/c2_crossed_20261118/`, `runs/taxonomy_sens_20261118/diff_vs_20261031.md`) and a few scripts contain passages or comments in Traditional Chinese; their tables use the English labels of the paper.

## Data

You must obtain the data yourself and accept its licence or rule set.

* GSDC 2020 development data (Fu et al. 2020), CC BY 4.0: <https://www.kaggle.com/datasets/google/android-smartphones-high-accuracy-datasets>. The reference trajectories of the study come from it.
* Google Smartphone Decimeter Challenge 2022: <https://www.kaggle.com/competitions/smartphone-decimeter-2022/data>. The 2022 competition re-released the 2020 development drives with a weighted-least-squares (WLS) position baseline; the noise pool of the simulator is that WLS solution minus the reference.

**The 2022 competition data may not be redistributed (competition rules, Section 7B).** The WLS baseline used with the 2020 drives comes from that re-release and is subject to the same rules. Read and accept the rules on the competition page before downloading. This repository contains none of that data. Do not commit it: `.gitignore` excludes `data/`.

Put downloaded data under `data/` (paths are read by `src/coast/paths.py` and the runner scripts).

Citation for the dataset: G. Fu, M. Khider, and F. van Diggelen, "Android raw GNSS measurement datasets for precise positioning," in *Proc. ION GNSS+ 2020*, pp. 1925-1937, doi:10.33012/2020.17628. Cite the competition page above for the 2022 re-release.

## Install

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements-lock.txt   # exact versions this code was run with (numpy, scipy, pandas, matplotlib, pillow, pytest)
pip install -e . --no-deps             # the package itself
```

Python 3.10 or newer (the lock file was made with Python 3.12.3). `pyproject.toml` is a frozen file and is kept byte-identical; it lists only numpy and scipy (and pytest as the `test` extra). The analysis and figure scripts also need pandas and matplotlib, and `scripts/export_submission_figs.py` needs pillow, so install from the lock file. `requirements-lock.txt` is the `pip freeze` of the author's local environment: numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2, pytest 9.1.1 and their dependencies. The formal runs were executed in Kaggle kernels, where package versions can differ.

## Quick checks (no data needed)

```bash
python -I scripts/smoke_test.py       # imports, the C5 freeze manifest, one numeric assertion
python -I scripts/verify_manifest.py  # per-entry status of the C5 freeze manifest
pytest -q                             # unit tests; tests that need withheld files are skipped
```

## Verifying the C5 freeze manifest

The design of the second-filter check was frozen before its run. `research/phase3/stage5/C5_FREEZE_MANIFEST.json` lists SHA-256 hashes of the 26 files that can change a stage-1 result and a digest of the noise pool; the SHA-256 of the manifest itself was recorded outside the manifest at freeze time (`427187d7261b7bacc608f4bd3d3416b8b2498f678a6657562b46cc6eb6f2561d`). The freeze is self-recorded (git history under the author's control); there is no third-party timestamp. That history is in the author's private repository; this public repository starts from a single snapshot commit.

`python -I scripts/verify_manifest.py` checks the manifest hash and each entry and prints `OK`, `EDITED`, `ABSENT` or `MISMATCH`. Expected result in this repository: 23 entries `OK`; 2 `EDITED` for the public release (`research/phase3/stage5/C5_DESIGN.md` and `scripts/c5_build_kernel.py`: the Kaggle account name was replaced by `YOUR_KAGGLE_USERNAME`, plus a local path prefix removed in the design); 1 `ABSENT` (`research/phase3/stage5/c5_regress_ref.json`, per-drive reference values from the development data). The noise-pool digest cannot be recomputed without the development residuals. Exit code 0 only if every entry is `OK`; 1 if the only deviations are the documented `EDITED` and `ABSENT` ones; 2 for anything else.

`src/coast/c3_freeze.py` is the hashing helper that the C5 freeze uses. It is frozen and cannot be edited; it also contains file lists that belong to the other study mentioned above, and those files are not in this snapshot.

## Where each table, figure and supplement section comes from

`docs/claims_ledger_A.md` lists, for every number in the body of the paper, the file and section that holds its source, and says whether the number is copied, rounded or computed. Use it to check a number against the shipped outputs. Its Part 3 maps the supplement sections to output files and scripts, and Part 5c maps the figures to plotting code; the tables below are condensed from them. The line numbers in the ledger refer to the manuscript, which is not published (the column of quoted manuscript fragments is removed from this copy for now); the ledger ends with a list of the source paths it names that are not in this repository. "Shipped" below means the output file is in `runs/`.

### Tables and figures

| Item | Source in this repository | Reproducible here? |
|---|---|---|
| Table 1 (terms) | definitions, no data | not applicable |
| Table 2 (ten fault families) | constants `FAULT_GRID` in `src/coast/c2.py` | yes (code constants) |
| Table 3 (what was fixed in advance) | process records (design and history of the plan); design values in `src/coast/c2.py` | design values yes; process records not shipped |
| Table 4 (coverage change and detection power by fault family) | `runs/c2_formal_20261025/report_auto.md` Section 3 (`scripts/c2_analyze.py`); velocity-NIS column from `runs/c2_velnis_20261031/tables/power_all.csv`; classification from `runs/taxonomy_sens_20261118/stability.csv` (`scripts/taxonomy_sens_unrounded.py`) | tables shipped; recomputing needs per-run files |
| Fig. 1 (design) | `python -I figures/make_figs_A_extra.py fig0` | yes (hand-drawn, no data) |
| Fig. 2 (coverage change against position-NIS power) | `figures/make_figs_A.py` (block "Fig 1"), reads `report_auto.md` Section 3 | yes |
| Fig. 3 (position-level severity) | `figures/make_figs_A.py` (block "Fig 2"), reads `report_auto.md` Section 3 | yes |
| Fig. 4 (classification heat map) | `python -I figures/make_fig4_v9.py`, reads `runs/taxonomy_sens_20261118/grid_long.csv` and `runs/c2_velnis_20261031/tables/power_all.csv` | yes |
| Fig. 5 (velocity channel) | `python -I figures/make_figs_A_extra.py` (function `fig4`), reads `runs/c2_velnis_20261031/tables/power_all.csv` | yes |

The program names in `figures/` run one lower than the figure numbers (program `fig0` writes Fig. 1, `fig1` Fig. 2, `fig2` Fig. 3, `fig3` Fig. 4, `fig4` Fig. 5). Figures are written to `figures/paper_A/` (git-ignored). `figures/make_figs_A.py` also rewrites `gen_tables.md` there. `scripts/export_submission_figs.py` converts the vector figures to submission files; it reads the manuscript, which is not in this repository, so it is kept only as a record.

### Online Resource 1

| Section | Content | Output files (shipped unless marked) | Scripts |
|---|---|---|---|
| A, B, C, D, E, J | fault catalog; all 38 levels; baselines and R*; gate comparison; thresholds and nominal test; R sensitivity | `runs/c2_formal_20261025/report_auto.md` | `scripts/c2_analyze.py`, `src/coast/c2.py` |
| F | the 20 harm hypotheses | `report_auto.md` Section 6; `runs/c2_crossed_20261118/crossed_se.csv` | `scripts/c2_analyze.py`, `scripts/c2_crossed_se.py` |
| G | cut-off sensitivity of the classification | `runs/taxonomy_sens_20261118/` (`stability.csv`, `grid_long.csv`, `stability.md`, `diff_vs_20261031.md`); earlier run `runs/taxonomy_sens_20261031/` | `scripts/taxonomy_sens_unrounded.py`, `scripts/taxonomy_sensitivity.py`, `scripts/taxonomy_table.py` |
| H | pipeline validation, initialization rule, order of events | not shipped (process records) | `scripts/g0.py`; synthetic tests in `tests/` |
| I | IMU gaps, resampler, irregular timestamps | `supp.md` not shipped | `scripts/c2_supp*.py` |
| K, L | other detectors; donor-date thresholds | `runs/c2_detectors_20261031/tables/power_all.csv` | `scripts/c2_detectors*.py`, `scripts/c2_supp_analyze.py` |
| M | velocity-innovation analysis | `runs/c2_velnis_20261031/tables/` (`power_all.csv`, `thresholds.csv`, `consistency.csv`); `velnis.md` and `redteam.md` not shipped | `scripts/c2_velnis*.py` |
| N | filter, simulator and detector details | `src/coast/c2.py`, `synth.py`, `ekf.py`; `runs/r_est_20261024/R_table.csv` | none (code constants) |
| O | second-filter check (C5) | `runs/c5_stage1_20261107/report.md`, `result.json`; `research/phase3/stage5/C5_DESIGN.md`, `C5_FREEZE_MANIFEST.json` | `scripts/c5_*.py`, `src/coast/c5_*.py`, `tests/test_c5_b1.py` |
| P | literature, history of the analysis plan, wording | process records, not shipped | none |
| Q | seeds as a crossed factor; recomputed intervals | `runs/c2_crossed_20261118/` (`crossed_se.csv`, `report.md`, `intervals.csv`, `intervals_report.md`) | `scripts/c2_crossed_se.py`, `scripts/c2_crossed_intervals.py`, `scripts/c2_seed_share_check.py` (its output file is not shipped) |

## Reproducing results

| Item | Command / source | Reproducible here? |
|---|---|---|
| Unit tests, synthetic pipeline checks | `pytest -q` | Yes |
| C5 freeze manifest | `python -I scripts/verify_manifest.py` | Yes, with the documented deviations above |
| Figures 1 to 5 | `python -I figures/make_figs_A.py`, `python -I figures/make_figs_A_extra.py`, `python -I figures/make_fig4_v9.py` | Yes, from the shipped aggregate tables in `runs/` |
| Tables (C2 power, detectors, classification, crossed seeds) | Shipped in `runs/` (see the tables above) | Tables are shipped. Re-running C2 needs the 2020 dataset and many Kaggle CPU hours (`scripts/c2_build_kernel.py`, `scripts/c2_run.py`, `scripts/c2_analyze.py`); the noise assets it embeds (per-trace residual arrays) are not shipped, so the exact run cannot be repeated. The post hoc scripts `c2_crossed_se.py`, `c2_crossed_intervals.py`, `taxonomy_sens_unrounded.py` read the per-run files, and `c2_crossed_intervals.py` also the unpublished manuscript text |
| C5 second-filter check | `scripts/c5_build_kernel.py`, `scripts/c5_run.py`, `scripts/c5_analyze.py`; report in `runs/c5_stage1_20261107/` | The unit tests of the second filter run here (`tests/test_c5_b1.py`). The formal run needs the development noise pool and the withheld regression reference |

Kernel-building scripts (`scripts/*_build_kernel.py`) contain the placeholder `YOUR_KAGGLE_USERNAME`; set it to your own account before use. No Kaggle credentials are included.

## What cannot be reproduced from this repository

Numbers that need unpublished or third-party data (condensed from Part 5b of the ledger):

| Numbers | Depends on |
|---|---|
| Coverage changes, powers, baselines, thresholds (Table 4 and the text); velocity-channel powers; other statistics and donor thresholds; classification stability (Fig. 4) | Per-run result files of the C2 runs (`results_formal.jsonl`, `results_base.jsonl`, velocity and detector `results.jsonl`, resampler runs), which are not shipped. The unrounded values (for example -0.09992, -0.15064, 0.0686) exist only there |
| Crossed-seed recomputation (Section Q); the 17 drives and 8 dates of the noise pool | the same per-run files; the drive records; the development residuals. The R table is computed from the competition WLS positions minus the SPAN reference of the development drives |
| Second-filter check (Section O) | per-run results of the C5 run and the frozen regression reference `c5_regress_ref.json` (withheld); `report.md` and `result.json` are the aggregates |

Withheld files: per-run and per-trace result files (`*.jsonl`, `*.npz`), `research/phase3/stage5/c5_regress_ref.json` (per-drive reference values of the C5 regression check), `runs/c2_crossed_20261118/seed_share_check.txt` (per-drive listing, output of `scripts/c2_seed_share_check.py`), the narrative reports `detectors.md`, `supp.md`, `velnis.md`, `redteam.md` and `posthoc.md` of the C2 follow-up runs, Kaggle kernel logs and outputs, the manuscript and supplement, review and process records.

`runs/r_est_20261024/R_table.csv` ships because it holds only dataset-level and model-level noise estimates (aggregates by dataset and phone model). The study uses its rows for the 2020 development drives. The file is one of the frozen files and is kept byte-identical, so it also holds the dataset-level and model-level rows of the 2022 and 2023 competition data that the other study mentioned above uses. The shipped C2 tables are aggregates of simulation runs: the trajectories come from the GSDC 2020 development data (CC BY 4.0, attribution above) and the injected position noise from the WLS baseline of the 2022 re-release of those drives. No per-epoch or per-trace value is included.

## Layout

```
src/coast/                 filter, synthetic injection, C2 and C5 pipelines and analyses, freeze helper
scripts/                   runners, analysis and table scripts, Kaggle kernel builders, smoke test, manifest check
tests/                     unit tests (synthetic data)
figures/                   figure scripts
docs/                      number ledger (number -> source file)
research/phase3/stage5/    C5 design (frozen) and freeze manifest
runs/                      aggregate result tables and reports shipped for reproduction of tables and figures
requirements-lock.txt      package versions of the author's environment
```

## AI assistance

The code and the analyses were written and executed by Anthropic's Claude (through Claude Code) under the author's direction. The author set the research question, scope and direction, reviewed the results and takes responsibility for the content. The disclosure in Section 3.3 of the paper describes this in full.

## Licence

Code: MIT (see `LICENSE`). The licence covers this repository's code and aggregate tables only. It grants no rights to the GSDC data, which remain under their own terms.
