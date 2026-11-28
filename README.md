# coast: code for a synthetic fault-injection study of GNSS/INS outage coverage

Code, the freeze records and frozen code of two analyses, the frozen design of one of them, and aggregate results behind the paper

> Hao-Ting Ho, *What a GNSS Position-Innovation Check Cannot See During Outages: A Synthetic Fault-Injection Study.*

Status: pre-publication snapshot that accompanies the journal submission of the manuscript. Citation details will be added when the paper is public. The section on Run 2 below follows draft 10 of the manuscript (Tables 1 to 6, Figs. 1 to 4, Online Resource 1 Sections S1 to S12 for Run 2 and A to Q for Run 1). The sections on Run 1 and the ledger `docs/claims_ledger_A.md` keep the numbering of the earlier version (Tables 1 to 4, Figs. 1 to 5).

The experiments behind the paper: Run 1, which is C2 (synthetic fault injection on the GSDC 2020 development drives) with its follow-up analyses (classification and its cut-off sensitivity, crossed seed factor, velocity-innovation statistic, other detectors, supplementary runs), and C5 (second-filter check); and Run 2, a re-run of the same simulation with new random realizations whose analysis rules were fixed after Run 1 had been seen and before any Run 2 output existed (section "Run 2" below).

Some modules are shared with another study that has not been published. That study's design documents and results are not part of this snapshot.

## What is, and is not, in this repository

In: the `coast` package (`src/coast`), the analysis scripts (`scripts/`), unit tests (`tests/`), the frozen C5 design with its freeze manifest (`research/phase3/stage5/`), the freeze manifest of Run 2 with its output-format description and frozen code (`research/phase3/stage6/`, `scripts/r2_*.py`, `src/coast/r2*.py`, `tests/test_r2*.py`), the figure scripts (`figures/`, `paper_A/`), the number ledger of the earlier version that maps every number of the paper to its source (`docs/claims_ledger_A.md`), the list of Run 2 numbers that depend on unreleased files (`docs/run2_numbers_and_unreleased_files.md`), and the aggregate result tables and reports that the paper reports (`runs/`).

Not in (by design): any competition data and any per-epoch, per-trace, per-run or per-world derived data (`*.npz`, `*.jsonl`, per-run result files, `c5_regress_ref.json`, `r2_regress_ref.json`), Kaggle kernel outputs and logs, run logs, the manuscript and its supplement, review and process records. Two items that are listed by trajectory are in: the table of false-alarm rates by drive in the Run 2 report (Section 6.1 of `runs/r2_formal_20261128/report_r2.md`, and the same rates in `result_r2.json`), and the 17 window start offsets of Run 1 (`runs/c2_supp_20261030/toff.json`), an input that the Run 2 code reads and that is listed in the Run 2 freeze manifest. The file names in the list of output hashes (`runs/r2_formal_20261128/R2_OUTPUT_MANIFEST.json`) also carry drive names and seeds, with hashes and sizes only. The frozen design document of Run 2 (`research/phase3/stage6/R2_DESIGN.md`, Traditional Chinese) is listed in the Run 2 manifest but is not in this snapshot.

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

Python 3.10 or newer (the lock file was made with Python 3.12.3). `pyproject.toml` is a frozen file and is kept byte-identical; it lists only numpy and scipy (and pytest as the `test` extra). The analysis and figure scripts also need pandas and matplotlib, and `scripts/export_submission_figs.py` needs pillow, so install from the lock file. `requirements-lock.txt` is the `pip freeze` of the author's local environment: numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2, pytest 9.1.1 and their dependencies. The formal runs of Run 1 and of the C5 check were executed in Kaggle kernels, where package versions can differ; Run 2 was run in the author's local environment, with the versions of the lock file.

## Quick checks (no data needed)

```bash
python -I scripts/smoke_test.py       # imports, the C5 freeze manifest, one numeric assertion
python -I scripts/verify_manifest.py  # per-entry status of the C5 freeze manifest
python -I scripts/verify_r2_manifest.py  # the Run 2 freeze manifest (see "Run 2"); exit code 1 is the expected one here
pytest -q                             # unit tests; 13 are skipped (11 of the Run 2 code need withheld files, 2 need a library that is not in this snapshot)
```

One test of `tests/test_r2.py`, `test_freeze_file_list_contains_the_analysis_inputs_and_has_no_duplicates`, checks that every file of the Run 2 freeze list is present. Five entries of that list are not shipped (the withheld entries listed under "Run 2"), so the test fails in this repository instead of being skipped. The tests are frozen files and cannot be changed. Four other tests of the same file (`test_resume_atomic_files_and_failure_isolation`, `test_cross_process_content_digest_independent_of_shard_count`, `test_formal_and_baseline_refuse_to_start` and `test_resume_requires_same_manifest_versions_and_files`) read `runs/c2_supp_20261030/toff.json`, which is shipped; run on their own in a clean clone, these four pass and the one above fails. The simplest way to run the rest: `pytest -q --deselect tests/test_r2.py::test_freeze_file_list_contains_the_analysis_inputs_and_has_no_duplicates`.

## Verifying the C5 freeze manifest

The design of the second-filter check was frozen before its run. `research/phase3/stage5/C5_FREEZE_MANIFEST.json` lists SHA-256 hashes of the 26 files that can change a stage-1 result and a digest of the noise pool; the SHA-256 of the manifest itself was recorded outside the manifest at freeze time (`427187d7261b7bacc608f4bd3d3416b8b2498f678a6657562b46cc6eb6f2561d`). The freeze is self-recorded (git history under the author's control); there is no third-party timestamp. That history is in the author's private repository; this public repository starts from a single snapshot commit.

`python -I scripts/verify_manifest.py` checks the manifest hash and each entry and prints `OK`, `EDITED`, `ABSENT` or `MISMATCH`. Expected result in this repository: 23 entries `OK`; 2 `EDITED` for the public release (`research/phase3/stage5/C5_DESIGN.md` and `scripts/c5_build_kernel.py`: the Kaggle account name was replaced by `YOUR_KAGGLE_USERNAME`, plus a local path prefix removed in the design); 1 `ABSENT` (`research/phase3/stage5/c5_regress_ref.json`, per-drive reference values from the development data). The noise-pool digest cannot be recomputed without the development residuals. Exit code 0 only if every entry is `OK`; 1 if the only deviations are the documented `EDITED` and `ABSENT` ones; 2 for anything else.

`src/coast/c3_freeze.py` is the hashing helper that the C5 freeze uses. It is frozen and cannot be edited; it also contains file lists that belong to the other study mentioned above, and those files are not in this snapshot.

## Run 2: the second, pre-specified run

Run 2 repeats the experiment of Run 1 on the same 17 trajectories, noise pool, window starts and noise-day rule, with new random
realizations. Its analysis rules were written after Run 1 had been seen and before any Run 2 output existed, and the files that
can change a Run 2 result were hashed before the run. This is a robustness check against the random realization, not an
independent replication. The numbers of the article come from Run 2; Run 1 is kept in the supplement.

### Files

| What | Where |
|---|---|
| freeze manifest (37 frozen files; its SHA-256 is the one committed in `R2_FREEZE_SHA256.txt`) | `research/phase3/stage6/R2_FREEZE_MANIFEST.json` |
| output format of the simulation | `research/phase3/stage6/R2_OUTPUT_SCHEMA.md` (Traditional Chinese) |
| simulation, freeze and analysis code | `src/coast/r2.py`, `src/coast/r2_analysis.py`, `scripts/r2_run.py`, `scripts/r2_freeze.py`, `scripts/r2_analyze.py` |
| unit tests of the Run 2 code | `tests/test_r2.py`, `tests/test_r2_analysis.py` |
| manifest check | `scripts/verify_r2_manifest.py` |
| machine-generated analysis report and result file (byte-identical to the files the analysis wrote; hashes in `R2_OUTPUT_MANIFEST.json`) | `runs/r2_formal_20261128/report_r2.md`, `result_r2.json` |
| SHA-256 of all 2,609 Run 2 output files | `runs/r2_formal_20261128/R2_OUTPUT_MANIFEST.json` |
| run configuration (seed lists) | `runs/r2_formal_20261128/run_config_baseline.json`, `run_config_formal.json` |
| post hoc checks made after the Run 2 results were seen (descriptions, not part of the frozen analysis) | `runs/r2_posthoc_20261128/` (`gate_rejections.txt` from `scripts/r2_posthoc_gate.py`; `per_drive_concentration.txt`) |
| programs for the figures and the supplement tables of the article | `paper_A/make_figs_A_v10.py`, `paper_A/make_supp_tables_A_v10.py` |
| Run 2 numbers that depend on unreleased files | `docs/run2_numbers_and_unreleased_files.md` |

### Timing evidence and how to verify it

The SHA-256 of the freeze manifest was committed to this repository, as the one-line file `R2_FREEZE_SHA256.txt` (commit `0004d56`,
committer date 2026-11-28T00:23:29+08:00 = 2026-11-27T16:23:29Z), before the Run 2 simulation started. The files themselves were
not public at that time; they are added in later commits, which sit on top of `0004d56` (the history was not rewritten). The
freeze is self-recorded: the commit date and the time of the push are the only time evidence, and there is no third-party
registration.

```bash
git log --format='%h %cI %s' -- R2_FREEZE_SHA256.txt                          # the commit that holds the hash
cat R2_FREEZE_SHA256.txt                                                       # date, tag name, hash
sha256sum research/phase3/stage6/R2_FREEZE_MANIFEST.json                       # must print the same hash
python -I scripts/verify_r2_manifest.py                                        # the manifest hash, then each of its 37 entries
```

`verify_r2_manifest.py` prints `OK`, `ABSENT` or `MISMATCH` for each entry. Expected result in this repository: 32 entries `OK`
and 5 `ABSENT`, exit code 1 (exit code 0 only if all 37 are present and `OK`; 2 for a mismatch or an undocumented absence). The 32
entries are the code, tests and output-format file of Run 2 and the files of the earlier analyses that Run 2 reuses
(`src/coast/*`, `pyproject.toml`, `scripts/c2_*`, `runs/r_est_20261024/R_table.csv`, `runs/c2_supp_20261030/toff.json`, `tests/conftest.py`); they are byte-identical
to the frozen files. The manifest also records the SHA-256 of the C5 manifest (checked by the script against
`research/phase3/stage5/C5_FREEZE_MANIFEST.json`), the SHA-256 of the C3 manifest (not shipped, not checkable), the digest of
the noise pool (needs the development residuals, not checkable), the package versions and the seed sets.

### Files in the manifest that are not in this repository

| Entry | Why it is not shipped |
|---|---|
| `runs/c2_formal_20261025/merged/results_base.jsonl`, `results_formal.jsonl` and `runs/c2_velnis_20261031/out/results.jsonl` | per-run result files of Run 1 (per-run and per-world derived data; the data rule of this repository) |
| `research/phase3/stage6/r2_regress_ref.json` | regression reference: stored per-world values of six Run 1 worlds (three drives) and per-drive window offsets |
| `research/phase3/stage6/R2_DESIGN.md` | the frozen design document (Traditional Chinese): not part of this snapshot |

What this means for an outsider: the hash list proves that these five files existed in this exact form when the manifest was
made, and anyone who later obtains them can check them against it; it does not let an outsider read them, and it does not let
anyone check that Run 2 read these inputs and no others. The per-run result files of Run 1 and the regression reference are hashed, not published, so the Run 2 analysis cannot be
rerun here. For the 32 shipped entries the claim is the strong one: they are the bytes that were frozen.

`runs/c2_supp_20261030/toff.json` (the 17 window start offsets of Run 1, 478 bytes) is shipped because the Run 2 code reads it; it is one of the frozen files. One unit test of the Run 2 code checks that every file of the freeze list is present and fails here because of the five absent entries; see "Quick checks".

### The Run 2 output hash list is not part of the freeze

`runs/r2_formal_20261128/R2_OUTPUT_MANIFEST.json` (SHA-256 and size of every output file of the run: 2,609 files, 2.19 GB, made on
2026-11-28 04:42, after the analysis) was produced by a bookkeeping step outside the frozen code, as its `note` says. It was not in the manifest of the freeze. The
per-world files (`worlds/*.jsonl`, `*.npz`, `*.done`) and the run logs it lists are not released; their names are
`<drive>_s<seed>`, the design grid. `report_r2.md` and `result_r2.json` are listed there, and the files in this repository have the listed
SHA-256 values (`sha256sum runs/r2_formal_20261128/report_r2.md runs/r2_formal_20261128/result_r2.json`).

### Tables, figures and supplement sections of draft 10

| Item | Source in this repository | Reproducible here? |
|---|---|---|
| Table 1 (terms) | definitions | not applicable |
| Table 2 (ten fault families) | constants `FAULT_GRID` in `src/coast/c2.py`; Run 2 additions in `src/coast/r2.py` | yes (code constants) |
| Table 3 (what was fixed in advance) | the freeze manifest, the commit history of this repository; process records | hash and commit date yes; process records not shipped |
| Table 4 | `report_r2.md` Section 5 (effect sizes d, coverage changes by level) and `result_r2.json` (`d`, `dcov`) | copy-check; recomputing needs per-run files |
| Table 5 | `report_r2.md` Sections 6.1, 6.2, 6.4 (false-alarm rates, detection power, CUSUM) and `result_r2.json` (`v4`, `det`, `seq`) | copy-check |
| Table 6 | `report_r2.md` Section 5 ("Table T-R") and Section 9 (H8, H9) | copy-check |
| Fig. 1 (design) | `v10_fig1_design`, schematic | yes (no data) |
| Figs. 2 to 4 | `v10_fig2_harm_vs_shift`, `v10_fig3_position_level`, `v10_fig4_flagged_share`, from `result_r2.json` | yes |
| Figs. S1 to S5 | `v10_figS1_effect_sizes` to `v10_figS5_flagged_share_other`, from `result_r2.json` (Fig. S2 also reads the H7 table of `report_r2.md`) | yes |
| Online Resource 1, S1 (what Run 2 is, timing) | the manifest, the commit history; the supplement itself is not published | hash and commit date yes |
| S2 (validity gates, false-alarm rates) | `report_r2.md` Sections 1 and 6.1 (6.1 includes the table of false-alarm rates by drive) | copy-check |
| S3 to S4 (effect sizes, coverage changes, harm tests) | `report_r2.md` Sections 3, 4 and 5 | copy-check |
| S5 to S7 (detectors, sequential tests, R settings) | `report_r2.md` Sections 6, 7, 5 (Table T-R) and 9 | copy-check |
| S8 (one-second account) | `report_r2.md` Section 8 | copy-check |
| S9, S12 (Run 1 findings re-run; where the runs differ) | `report_r2.md` Sections 9 and 10, with the Run 1 columns | copy-check |
| S10 (residual statistic, serial correlation, 1 ms band) | `report_r2.md` Sections 6.5 and 11 | copy-check |
| S11 (post hoc) | `runs/r2_posthoc_20261128/`; the per-drive values of the decomposition are not shipped | copy-check for the gate and the concentration summary |

Run the figure program from the repository root with `python -I paper_A/make_figs_A_v10.py` (it needs matplotlib and the font
Liberation Sans; it writes `paper_A/fig/`, which is git-ignored). It reads only `result_r2.json` and `report_r2.md`. The figure
files of the article are not part of this repository.
`paper_A/make_supp_tables_A_v10.py` builds the tables of the supplement from the same result file, but it also reads files that
are not released (the supplement of the earlier version, the per-drive values of the post hoc decomposition, the frozen design,
the environment file). In a clean clone it stops at the first of them, `paper_A/supplement_A_v9.md` (`FileNotFoundError`), so it cannot be run from this repository.

## Run 1 (first round): where each table, figure and supplement section comes from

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
| Unit tests, synthetic pipeline checks | `pytest -q` | Yes, except the one Run 2 test named under "Quick checks" |
| C5 freeze manifest | `python -I scripts/verify_manifest.py` | Yes, with the documented deviations above |
| Run 2 freeze manifest | `python -I scripts/verify_r2_manifest.py` | Yes: 32 entries `OK`, 5 `ABSENT` (see "Run 2") |
| Figures of draft 10 (Figs. 1 to 4, S1 to S5) | `python -I paper_A/make_figs_A_v10.py` | Yes, from `runs/r2_formal_20261128/` |
| Run 2 results | `runs/r2_formal_20261128/report_r2.md`, `result_r2.json` | Numbers can be read and copy-checked; recomputing needs the per-run files, which are not shipped |
| Figures 1 to 5 | `python -I figures/make_figs_A.py`, `python -I figures/make_figs_A_extra.py`, `python -I figures/make_fig4_v9.py` | Yes, from the shipped aggregate tables in `runs/` |
| Tables (C2 power, detectors, classification, crossed seeds) | Shipped in `runs/` (see the tables above) | Tables are shipped. Re-running C2 needs the 2020 dataset and many Kaggle CPU hours (`scripts/c2_build_kernel.py`, `scripts/c2_run.py`, `scripts/c2_analyze.py`); the noise assets it embeds (per-trace residual arrays) are not shipped, so the exact run cannot be repeated. The post hoc scripts `c2_crossed_se.py`, `c2_crossed_intervals.py`, `taxonomy_sens_unrounded.py` read the per-run files, and `c2_crossed_intervals.py` also the unpublished manuscript text |
| C5 second-filter check | `scripts/c5_build_kernel.py`, `scripts/c5_run.py`, `scripts/c5_analyze.py`; report in `runs/c5_stage1_20261107/` | The unit tests of the second filter run here (`tests/test_c5_b1.py`). The formal run needs the development noise pool and the withheld regression reference |

Kernel-building scripts (`scripts/*_build_kernel.py`) contain the placeholder `YOUR_KAGGLE_USERNAME`; set it to your own account before use. No Kaggle credentials are included.

## What cannot be reproduced from this repository

For Run 2 see `docs/run2_numbers_and_unreleased_files.md`. The rest of this section concerns Run 1 and C5.

Numbers that need unpublished or third-party data (condensed from Part 5b of the ledger):

| Numbers | Depends on |
|---|---|
| Coverage changes, powers, baselines, thresholds (Table 4 and the text); velocity-channel powers; other statistics and donor thresholds; classification stability (Fig. 4) | Per-run result files of the C2 runs (`results_formal.jsonl`, `results_base.jsonl`, velocity and detector `results.jsonl`, resampler runs), which are not shipped. The unrounded values (for example -0.09992, -0.15064, 0.0686) exist only there |
| Crossed-seed recomputation (Section Q); the 17 drives and 8 dates of the noise pool | the same per-run files; the drive records; the development residuals. The R table is computed from the competition WLS positions minus the SPAN reference of the development drives |
| Second-filter check (Section O) | per-run results of the C5 run and the frozen regression reference `c5_regress_ref.json` (withheld); `report.md` and `result.json` are the aggregates |

Withheld files: per-run and per-trace result files (`*.jsonl`, `*.npz`), `research/phase3/stage5/c5_regress_ref.json` (per-drive reference values of the C5 regression check), `runs/c2_crossed_20261118/seed_share_check.txt` (per-drive listing, output of `scripts/c2_seed_share_check.py`), the narrative reports `detectors.md`, `supp.md`, `velnis.md`, `redteam.md` and `posthoc.md` of the C2 follow-up runs, Kaggle kernel logs and outputs, the manuscript and supplement, review and process records. For Run 2 also: the per-world outputs (`worlds/`), the run logs and the environment file (their hashes are in `R2_OUTPUT_MANIFEST.json`), and the five manifest entries listed under "Run 2".

`runs/r_est_20261024/R_table.csv` ships because it holds only dataset-level and model-level noise estimates (aggregates by dataset and phone model). The study uses its rows for the 2020 development drives. The file is one of the frozen files and is kept byte-identical, so it also holds the dataset-level and model-level rows of the 2022 and 2023 competition data that the other study mentioned above uses. The shipped C2 tables are aggregates of simulation runs: the trajectories come from the GSDC 2020 development data (CC BY 4.0, attribution above) and the injected position noise from the WLS baseline of the 2022 re-release of those drives. No per-epoch or per-trace value is included.

## Layout

```
src/coast/                 filter, synthetic injection, C2 and C5 pipelines and analyses, freeze helper
scripts/                   runners, analysis and table scripts, Kaggle kernel builders, smoke test, manifest check
tests/                     unit tests (synthetic data)
figures/                   figure scripts (Run 1 and the earlier version of the article)
paper_A/                   figure and supplement-table programs of draft 10 (Run 2)
docs/                      number ledger of the earlier version; Run 2 numbers that depend on unreleased files
research/phase3/stage5/    C5 design (frozen) and freeze manifest
research/phase3/stage6/    Run 2 freeze manifest and output-format description
runs/                      aggregate result tables and reports shipped for reproduction of tables and figures (Run 1, C5, Run 2)
R2_FREEZE_SHA256.txt       hash commitment of the Run 2 freeze manifest (commit 0004d56)
requirements-lock.txt      package versions of the author's environment
```

## AI assistance

The author used a generative AI tool (Claude, Anthropic) to assist with writing the code and running the analyses. The research direction and topic were decided by the author, and every decision and result was reviewed and approved by the author. The paper carries the corresponding statement on the use of AI tools.

## Licence

Code: MIT (see `LICENSE`). The licence covers this repository's code and aggregate tables only. It grants no rights to the GSDC data, which remain under their own terms.
