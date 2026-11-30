# What cannot be recomputed from this repository

Three levels of "recompute":

1. **From the shipped files alone** (no outside data): the tables and figures that are printed from the result files: `scripts/make_tables.py` (Table 4, S4, S5, S9, S9b, S10b, S12) and
   `figures/make_figs_v14.py`, `figures/make_figs_v10_supp.py` (Fig. 1 to 4, S1 to S3). Exception: Table S9c and Fig. 5, see below.
2. **With the per-run summaries of Experiment 2** (`data/exp2_run_summaries.csv.gz`; not in the repository, available from the author on request): `python -I scripts/recompute_exp2.py`
   recomputes every number of the frozen analysis of Experiment 2 except those in the table below, the three post hoc analyses, and the shares of position updates skipped by the
   innovation gate (Sections 4.1 and 4.4; `scripts/r2_posthoc_gate.py`, text identical to the shipped `gate_rejections.txt`), and compares them with the shipped files.
3. **Not at all here**: numbers that need the per-update series (about 1,100 updates per run), the fork arrays, the world files or the noise pools, which are not released (the noise pool
   is made of competition data; the series carry the noise-day structure of the pool).

Not rebuildable from the shipped files, with or without the summaries:

* Table S9c of Online Resource 1 (worlds and flagged worlds by noise day) and the by-noise-day entries of the post hoc analysis in `posthoc_v14.json` (composition by noise day, flags
  by noise day, composition of each seed by noise day): not released, because with the public noise-day rule such counts identify the recording days of the noise pool. The
  shipped `posthoc_v14.json` and `POSTHOC_V14_REPORT.md` are the versions without these entries; the other numbers of the post hoc analysis are the same.
* Fig. 5 of the article (classes of nine levels in Experiments 2 and 3): drawn from Table S18 of Online Resource 1; the values of Experiment 3 are not in the repository.

| Number | Where in the article | Why not |
|---|---|---|
| Serial dependence of the innovations (Ljung-Box, lag-1 autocorrelation) | Online Resource 1, S4.2 | Needs the series (frozen analysis section `dependence`) |
| Residual statistic J, correlation of run means with the full series | Online Resource 1 | Needs the series (frozen analysis section `jp`) |
| Error growth after the outage start (fork arrays) | Online Resource 1, S4.3 | Needs the fork arrays (frozen analysis section `forks`) |
| Validity gates V1 (identity of the program and environment) and V2 (self-consistency of the series) | `docs/validity_gates.md` | Need the world files with their `.done` records |
| Diagnoses of Experiment 3 (S5.3) | Online Resource 1, S5.3 | Experiment 3 is not validated; its per-run summaries are available on request |
| Experiment 1 per-run results | Online Resource 1, S6 | Not released (per-run derived data); the reports in `results/exp1/` are |
| Noise pools, development residuals, the noise-pool digest in the freeze manifest | Section 3.1 | Competition data; not redistributable |

The result files of the sections in the table are shipped in `results/exp2/result_r2.json` (the keys `dependence`, `jp`, `forks`, `run1`, `gates`) and are exactly the files that the frozen
analysis wrote, with the 17 trajectory names replaced by `T01` to `T17`.
