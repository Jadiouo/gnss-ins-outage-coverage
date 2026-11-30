# data/

This folder holds nothing but this file in the repository. Everything else under `data/` is ignored by git: it is where the competition data go if you run the simulator yourself
(see the README of the repository), and where you put the per-run summaries if you have asked the author for them.

| File | Content |
|---|---|
| `exp2_run_summaries.csv.gz` | **Not in the repository; available from the author on request.** Per-run summaries of Experiment 2: one row per run (one world, one level, one measurement-noise setting); 13,464 rows, 264 columns, comma-separated, gzip. No per-update series, no noise pool, no recording names or dates |

Why it is not released: the `trajectory`, `seed` and `noise_day` columns together, with the public rule that picks the noise day from the trajectory name and the seed
(`src/coast/c2.py`, `make_world`), identify the recording days of the competition data that the noise pool was made from. Those days are not released.

## exp2_run_summaries.csv.gz (format, for those who have the file)

A **world** is a trajectory, a noise day and a random seed; a **run** is one filter run of 1,500 s in a world at one level and one setting; the **twin** of a fault run is the run of the
same world without the error (`label = base`, same `setting`). Read the table with `coast.summaries.read_runs(path)` (returns run dicts in the format of the frozen analysis) or
with any CSV reader.

Row identity

| Column | Meaning |
|---|---|
| `trajectory` | `T01` to `T17`: the reference trajectories, numbered in the sort order of their recording names (the 17 names are listed in `DRIVES` in `src/coast/r2_analysis.py`) |
| `seed` | Random seed of the world. 3003 to 3008: fault worlds (17 x 6 = 102 worlds, 100 cells each); 3009 to 3024: calibration group (272 worlds, 6 cells); 3025 to 3040: check group (272 worlds, 6 cells) |
| `group` | `fault`, `cal` (calibration group: sets thresholds) or `val` (check group: measures false-alarm rates) |
| `label` | The level: `base` (no error) or `<kind>:<value>`: `delay` (s), `lever` (m), `offset` (m), `colorR` (s), `qscale` (Q ratio), `rscale` (R scale factor; R ratio = 1 / scale^2 in the article's notation, see Table 2), `biasdrift` (k), `gap` (s), `transpose`, `yaw90`, `biasdrift_late`. 38 levels of the grid plus `delay:0.001`, `biasdrift_late:6`, `biasdrift_late:16` |
| `setting` | Measurement-noise setting of the filter: `cal` (calibrated R, main), `cons` (enlarged), `rstar` (retuned per run), `rfix` (reduced), `cal_ng`, `rstar_ng` (innovation gate off) |
| `noise_day` | 1 to 8: the noise day of the world (numbered in date order; the dates are not released) |
| `rv`, `trRp_EN` | Variance factor of R and the trace of its east-north block used by this run |
| `failed`, `accepted` | 1 if the cell failed initialization / 1 if the world's initialization passed the gate |
| `nfork`, `mode`, `noise`, `phone`, `t_off`, `gate`, `n_epoch` | Number of outage starts; run mode; noise kind; phone model of the reference trajectory; window offset (s); innovation gate on (1); number of updates |

Statistics (blank where not defined or not computed; checks that need a series were computed for the `cal` setting only)

| Columns | Meaning |
|---|---|
| `cov.T`, `cov_eff.T` (T = 1, 2, 5, 10, 20, 30, 45, 60) | Outage coverage at T seconds: share of outage starts in the run whose true position is inside the reported 95% region; all outage starts, and those inside the fault-effective window |
| `sw.<w>.*` (w = `init`, `bias`) | Stored statistics of the window: number of updates and of updates skipped by the gate, mean and median position NIS, mean along-track innovation, correlation of NIS with speed |
| `x.<w>.*` | Run-average position NIS (`nis`), speed NIS (`nisv`), residual statistics `j_en`, `j_full`, number of updates `n`, `along`, `corr` |
| `mech.*` | Quantities of the one-second account (Section S4.3) and the ratio `rho` of the filter's position variance to R |
| `det.<w>.<check>|<parameter>|<y>` | Statistic of each sequential check: `c1`/`c2` CUSUM up/down, `c3`/`c3dn` window maximum/minimum (N = 30, 60, 300), `c1d`/`c3d` date-referenced versions, `c0|end`, `c0|any` (the cumulative sum of NIS exceeds the chi-squared 95th percentile at the window end / at any time), `c4a`/`c4b` in-run reference versions; `y` = `pos` (position NIS), `vel` (speed NIS), `pv`, `jen`, `jfull` |
| `bank.<w>.<pos|vel>.<k>`, `bank.<w>.n` | Run maximum of the sliding sum of the last k NIS values (k = 1, 2, 4, ..., 512), for the bank of cumulative monitors; number of updates in the window |

The windows: `init` = updates accepted after the initial burn-in; `bias` = updates after the bias drift has ramped up (used for bias-drift levels). Thresholds are not in the table: they
are computed from the calibration group by the analysis code, as in the article.

How the table was made: `scripts/export_run_summaries.py` (needs the per-world output of the simulation, which is not released). What reads it: `coast.summaries.read_runs`,
`scripts/recompute_exp2.py`, `scripts/r2_posthoc_*.py`. The statistic of each check is computed there by the
frozen analysis code (`src/coast/r2_analysis.py`), with parameters from the calibration group only.
