# paper/

The manuscript and its supplement are not part of this repository. This file gives the correspondence between the article (Sensitivity of Position-Innovation Checks to Errors That Reduce
Outage Coverage in a GNSS/INS Kalman Filter, version 14) and the repository.

* The article's statement of availability ("Data and code availability") and Online Resource 1 (Section S1, "Reproducibility", "What is reported", "Complete record") refer to this
  repository. The per-run summaries of Experiments 2 and 3 are not in the repository (tied to recording days of the competition data; available from the author on request, as the article says; the format of those of Experiment 2 is in `data/README.md`); the code is `src/` and `scripts/`; the full tables of Experiment 1, the timelines and the validity-gate
  records are `docs/experiment1_tables.md`, `docs/timeline.md`, `docs/validity_gates.md`; the analyses that were fixed before Experiment 2 and are not used in the article are in
  `results/exp2/result_r2.json` and `results/exp2/report_r2.md`.
* Table and figure numbers, commands and outputs: the table in the README ("How to reproduce each table and figure of the article").
* Terms: "world" = trajectory x noise day x seed; "fault world" and "twin"; "run" = one filter run; "Experiment 1, 2, 3" = "run 1, 2, 3" in file names (Experiment 1 is also "C2" in the older programs).
  Level codes in the files (`biasdrift:16`, `gap:4`, `qscale:0.1`, `rscale:4`, `lever:16`, ...) correspond to the labels of Table 2 and Online Resource 1, Table S2 (R ratio = 1 / rscale^2, e.g. `rscale:4` is R ratio 1/16).
* Experiment 3 (not validated): nothing of it is released except its two hash files. The article's Fig. 5 is drawn from Table S18 of Online Resource 1 and is not in this repository.
* Counts of worlds and flagged worlds by noise day (not given in Online Resource 1) cannot be rebuilt from the repository: the by-day numbers are not released (see the README, "Data, and what is not released").
