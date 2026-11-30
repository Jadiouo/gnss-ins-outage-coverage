# Sensitivity of position-innovation checks to errors that reduce outage coverage in a GNSS/INS Kalman filter

Code, aggregate results and freeze records behind the article

> Hao-Ting Ho, *Sensitivity of Position-Innovation Checks to Errors That Reduce Outage Coverage in a GNSS/INS Kalman Filter*, with its Online Resource 1.

**What this is.** A filter that fuses satellite navigation (GNSS) and inertial data reports how uncertain its position is, and users rely on that report most when the satellite signal is
lost. The article asks whether a health check that only works while the signal lasts, the normalized innovation squared (NIS) of the position measurement, warns of errors that make
that report wrong during an outage. We inject known errors into an extended Kalman filter in simulation, on real smartphone trajectories with real GNSS noise, remove the signal
periodically, and compare each run with an otherwise identical run without the error. This repository holds the simulator and filter, the analysis and figure programs, the
aggregate result files (tables by level, JSON), and the freeze records that show when each analysis was fixed. The per-run summaries of the main experiment (Experiment 2) are not
in it: they are available from the author on request (see "Data, and what is not released").

Without any outside data you can rebuild the article's tables and figures from the shipped result files, and check the freeze hashes (below). Recomputing the results from the
per-run summaries needs the summaries, which you can request.

## Quick start

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements-lock.txt     # the exact versions the code was run with (Python 3.12)
pip install -e . --no-deps               # the package `coast` (src/coast)

python -I scripts/make_tables.py         # Table 4 and Tables S4, S5, S9, S9b, S10b, S12 of the article, from the shipped result files -> results/recomputed/tables/
python -I figures/make_figs_v14.py       # Fig. 1 to 4 and Fig. S2 from the shipped result files -> figures/out/
python -I figures/make_figs_v10_supp.py  # Fig. S1 and S3 -> figures/out/
python -I scripts/verify_r2_manifest.py  # the freeze of Experiment 2 (see docs/freeze_and_hashes.md); exit code 1 is the expected one here
python -I scripts/verify_manifest.py     # the freeze of the second-filter check; exit code 1 is the expected one here
pytest -q                                # unit tests; see "Tests" below

# only with the per-run summaries of Experiment 2 (available from the author on request; put the file at data/exp2_run_summaries.csv.gz):
python -I scripts/recompute_exp2.py      # about 2 minutes, under 2 GB: recompute Experiment 2 from the summaries and compare with results/exp2/
```

The tables and figures are written to `results/recomputed/` and `figures/out/` (not tracked). They are built from the shipped result files, so they check the step from the result
files to the printed tables and figures, not the analysis itself. `recompute_exp2.py` checks the analysis: it recomputes the frozen analysis and the post hoc analyses from the
per-run summaries and compares them leaf by leaf with `results/exp2/`. With the summaries it compares 88,169 values and the largest absolute difference is 0; the tables it rebuilds are
text-identical to the tables built from the shipped files and the figures it redraws are pixel-identical to the shipped ones (when the font Liberation Sans is installed).

## How to reproduce each table and figure of the article

Table and figure numbers are those of the article ("Online Resource 1" = the supplement, tables S1 to S22). Commands are run from the repository root. "Shipped" files are in the
repository. Rows marked **summaries** need the per-run summaries of Experiment 2, which are available from the author on request and are not in the repository; the other rows run
from the shipped result files alone.

| Item | Command | Output |
|---|---|---|
| Table 4 (main results by level) | `python -I scripts/make_tables.py` | `results/recomputed/tables/table4.md` |
| Tables S4, S5, S9, S9b, S10b, S12 | `python -I scripts/make_tables.py` | `results/recomputed/tables/s4.md`, `s5.md`, `s9.md`, `s9b.md`, `s10b.md`, `s12.md` |
| Fig. 1 (design), Fig. 2, 3, 4, Fig. S2 | `python -I figures/make_figs_v14.py` | `figures/out/v14_fig1_design`, `v14_fig2_harm_vs_flag`, `v14_fig3_excess_by_check`, `v14_fig4_position_level`, `v14_figS_r_settings_paired` (.png, .pdf) |
| Fig. 5 (classes in Experiments 2 and 3) | not drawn here | the figure is drawn from Table S18 of Online Resource 1; the values of Experiment 3 are not in this repository |
| Fig. S1, Fig. S3 | `python -I figures/make_figs_v10_supp.py` | `figures/out/v10_figS1_effect_sizes`, `v10_figS3_pred_vs_obs` |
| Worlds and flagged worlds by noise day (the counts behind the twins' flag rate; not given in Online Resource 1) | not rebuildable here | the by-day numbers are not released (they identify the recording dates of the noise pool); available on request |
| Every number of the frozen analysis (Tables S2 and S3 thresholds and false-alarm rates, S6 to S8, S10, S11, S13, ...) | read `results/exp2/result_r2.json` (keys `d`, `dcov`, `det`, `seq`, `hyp`, ...) and the report `results/exp2/report_r2.md` | shipped. **summaries**: `python -I scripts/recompute_exp2.py` recomputes them to `results/recomputed/result_r2.json` and compares |
| Table S9b, S10b numbers; Section S3 text on the twins | read `results/exp2/posthoc_20261130/posthoc_v14.json` and `POSTHOC_V14_REPORT.en.md` (English; original `POSTHOC_V14_REPORT.md`) | shipped. **summaries**: `python -I scripts/r2_posthoc_v14.py` |
| Table S9, excess flagged shares of Table 4 | read `results/exp2/posthoc_20261128/excess_flags.json` | shipped. **summaries**: `python -I scripts/r2_posthoc_excess.py` |
| Table S12 (bank of cumulative monitors) | read `results/exp2/posthoc_20261128/bank_flags.json` | shipped. **summaries**: `python -I scripts/r2_posthoc_bank.py` |
| Share of updates skipped by the innovation gate (Sections 4.1, 4.4) | read `results/exp2/posthoc_20261128/gate_rejections.txt` | shipped. **summaries**: `python -I scripts/r2_posthoc_gate.py` (standard output) |
| Validity gates, timeline, freezes (Table S1 and the notes of S1) | `docs/validity_gates.md`, `docs/timeline.md`, `docs/freeze_and_hashes.md` | |
| Experiment 1 full tables | `docs/experiment1_tables.md` | `results/exp1/` |
| Tables 1 to 3, 5 and the tables of S1, S2, S15 to S22 | text of the article; Table 5 and the tables of S6 are summaries of the files above | |

Individual post hoc programs take `--summaries`, `--out-dir` and `--frozen-result` (see the top of each file). Numbers that need the per-update series are not recomputable even
with the summaries; `docs/not_recomputable.md` lists them. The released JSON of `r2_posthoc_v14.py` leaves out everything that is split by noise day (see below).

## What is in the repository

| Path | Content |
|---|---|
| `src/coast/` | The filter, simulator, fault injection, outage-coverage and analysis code (package `coast`). `summaries.py` reads and writes the per-run summary table (the table itself is available on request) |
| `scripts/` | Run, analysis, freeze and verification programs. `recompute_exp2.py` and `export_run_summaries.py` need the per-run summaries or the per-world output (not in the repository); `make_tables.py` and `compare_json.py` run from the result files; `r2_*` are the programs of Experiment 2 (frozen: `r2_run.py`, `r2_freeze.py`, `r2_analyze.py`; post hoc: `r2_posthoc_*.py`); `c2_*`, `c5_*`, `taxonomy_*` belong to Experiment 1 and the second-filter check |
| `tests/` | Unit tests |
| `data/` | Empty except for `README.md`, which describes the per-run summaries of Experiment 2 (13,464 runs; available on request, not tracked) |
| `results/exp2/` | Result files of Experiment 2: the frozen analysis (`result_r2.json`, `report_r2.md`), the post hoc analyses, the output manifest |
| `results/exp1/`, `results/c5_second_filter/` | Reports and tables of Experiment 1 and of the second-filter check |
| `figures/` | Figure programs and the figures of the article (Fig. 1 to 4, S1 to S3; Fig. 5 is not included) |
| `docs/` | Freezes and hashes, timeline, validity gates, Experiment 1 tables, what cannot be recomputed, original directory layout |
| `paper/` | Correspondence between the article and this repository (no manuscript) |
| `research/phase3/stage5/`, `research/phase3/stage6/`, `runs/r_est_20261024/`, `runs/c2_supp_20261030/` | Freeze manifests, the output-format description, and two input files that the frozen code reads at these paths. They stay where the frozen code expects them |
| `R2_FREEZE_SHA256.txt`, `R3_FREEZE_A_SHA256.txt`, `R3_FREEZE_B_SHA256.txt` | The three hash commitments (see below) |

**Language.** Some records were written in Traditional Chinese: the two post hoc reports of Experiment 2 (`results/exp2/posthoc_20261128/POSTHOC_REPORT.md`, `results/exp2/posthoc_20261130/POSTHOC_V14_REPORT.md`), the frozen design and output-format documents (`research/phase3/stage5/C5_DESIGN.md`, `research/phase3/stage6/R2_OUTPUT_SCHEMA.md`) and four reports of Experiment 1 (`results/exp1/c2_formal_20261025/report_auto.md`, `results/exp1/c2_crossed_20261118/report.md` and `intervals_report.md`, `results/exp1/taxonomy_sens_20261118/diff_vs_20261031.md`). Each has an English translation next to it with the suffix `.en.md`. The originals are kept unchanged, because they are the records written at the time (and, for the two frozen documents, the files whose hashes were committed); where a translation and its original differ, the original is authoritative. Some comments and printed messages in the analysis scripts are also in Chinese.

## Data, and what is not released

* **Reference trajectories.** The 17 trajectories come from the Google Smartphone Decimeter Challenge 2020 data (Fu et al. 2020), released under CC BY 4.0:
  <https://www.kaggle.com/datasets/google/android-smartphones-high-accuracy-datasets>. G. Fu, M. Khider, F. van Diggelen, "Android raw GNSS measurement datasets for precise
  positioning," *Proc. ION GNSS+ 2020*, pp. 1925-1937, doi:10.33012/2020.17628.
* **GNSS noise pool.** The simulator draws its GNSS noise from weighted-least-squares position solutions of the 2022 competition smartphone data minus the reference
  (<https://www.kaggle.com/competitions/smartphone-decimeter-2022/data>). That data is subject to the competition rules, which do not allow redistribution, so **no competition
  data and nothing at the level of a recording or an epoch is released**: not the noise pool, not the residuals, not the per-update series of any run, and not the dates or names of
  the recordings. To run the simulator yourself, obtain the data from the competition page, accept its rules, and put it under `data/` as read by `src/coast/paths.py`
  (`data/` is not tracked, except its `README.md`).
* **Per-run summaries of Experiment 2** (not released; available from the author on request): for every world and every level, the coverage at eight outage lengths, the run-average
  NIS (position, speed) in two windows, and the statistic of every check (13,464 rows; format in `data/README.md`). Why they are not in the repository: each row names the
  trajectory, the seed and the noise day of its world, and the noise day is chosen by a public rule from the trajectory and the seed (`src/coast/c2.py`). The numbers of the noise days
  are therefore enough to work out which recording days of the competition data the noise came from, and the recording days of that data are not released (see the previous
  item). Consequently the repository holds no table split by world, by run or by noise day: the results are aggregates by level, trajectory (T01 to T17) or setting. The
  scripts that need the summaries (`scripts/recompute_exp2.py`, `scripts/r2_posthoc_*.py`, `scripts/export_run_summaries.py`) are included so that the analysis can be read and, with
  the summaries, rerun; `docs/not_recomputable.md` says what can be rebuilt from the shipped files.
* **Experiment 3** is not valid by its own negative control (Section 5.2 of the article). Its design, summaries and output are not in this repository; the article says that its
  per-run summaries are available on request. Only its two hash files are here. Fig. 5 of the article is drawn from Table S18 of Online Resource 1 and is not included.
* **Experiment 1** per-run result files are not released (per-run derived data); the reports and tables written from them are (`results/exp1/`).
* The manuscript, its supplement and review records are not part of the repository.

## The three hash commitments

Before Experiment 2 and in two steps before Experiment 3, the SHA-256 of the list of files fixed for that experiment was committed to this repository, alone, in a one-line file, and
pushed before the experiment started. The files are:

| File | Commit | What it fixes |
|---|---|---|
| `R2_FREEZE_SHA256.txt` | `0004d56` | Experiment 2: the manifest `research/phase3/stage6/R2_FREEZE_MANIFEST.json` (37 files: design, code, tests, inputs) |
| `R3_FREEZE_A_SHA256.txt` | `524e688` | Experiment 3, stage A |
| `R3_FREEZE_B_SHA256.txt` | `7d81cac` | Experiment 3, stage B |

The commits and their push times are the only time evidence; there is no third-party registration. Later commits sit on top of these; the history was not rewritten. How to
verify: `docs/freeze_and_hashes.md`. The experiments are called Experiment 1, 2 and 3 in the article; in file names they are "run 1", "run 2" (R2) and "run 3" (R3), and Experiment 1
is also called C2 in the older programs.

## Tests

`pytest -q` runs the unit tests (about 5 minutes). Result in this repository, without the per-run summaries: 299 passed, 17 skipped, 1 xfailed (the frozen test below), no failures.

* One frozen test, `tests/test_r2.py::test_freeze_file_list_contains_the_analysis_inputs_and_has_no_duplicates`, checks that every file of the freeze list of Experiment 2 is
  present; five of them are hashed but not released, so it cannot pass here. The tests are frozen files and are not changed; `conftest.py` in the repository root marks this one test as
  an expected failure (`xfail`, strict), so it stays visible in the report.
* The skipped tests need files that are not released: 13 need the per-run results of Experiment 1, the per-world output of the simulation, the competition data or a library that is not
  in the lock file; 4 need the per-run summaries of Experiment 2 (available on request; with the file at `data/exp2_run_summaries.csv.gz` they run).
* `tests/test_summaries.py` is new: it checks the shipped result files (Table 4, no per-noise-day entries in the post hoc JSON, no per-run file tracked) and, when the per-run summaries are
  present, the summary table (counts, no dates or names) and its reader; those tests are skipped without the summaries.

## Citation and licence

See `CITATION.cff`. MIT licence (`LICENSE`).
