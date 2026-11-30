# Original layout of the working directory, and where its files are here

The analysis programs of Experiment 1 and the second-filter check were written for the author's working directory, in which results were written to `runs/<name>/`. Frozen
programs were not edited for this repository (their hashes are in the freeze manifests), so they still name those paths. The released outputs are at:

| Path in the programs | Path here |
|---|---|
| `runs/c2_formal_20261025/report_auto.md` | `results/exp1/c2_formal_20261025/report_auto.md` |
| `runs/c2_supp_20261030/supp.md` | `results/exp1/c2_supp_20261030/supp.md` (`toff.json` stays at its original path: frozen input) |
| `runs/c2_velnis_20261031/`, `runs/c2_detectors_20261031/`, `runs/c2_crossed_20261118/` | `results/exp1/<same name>/` |
| `runs/taxonomy_sens_20261031/`, `runs/taxonomy_sens_20261118/` | `results/exp1/<same name>/` |
| `runs/c5_stage1_20261107/` | `results/c5_second_filter/c5_stage1_20261107/` |
| `runs/r2_formal_20261128/` (`result_r2.json`, `report_r2.md`, `run_config_*.json`, output manifest) | `results/exp2/` |
| `runs/r2_posthoc_20261128/`, `runs/r2_posthoc_20261130/` | `results/exp2/posthoc_20261128/`, `results/exp2/posthoc_20261130/` |
| `runs/r_est_20261024/R_table.csv` | unchanged (frozen input) |
| the figure program of the article's version 14 | `figures/make_figs_v14.py` |
| `research/phase3/stage5/`, `research/phase3/stage6/` | unchanged (freeze manifests and the output-format description) |

Programs that read per-run result files of Experiment 1, the per-world output of the simulation, or the competition data cannot be run here; they are shipped as the record of how
the files in `results/` were made. `scripts/taxonomy_sensitivity.py` and `scripts/taxonomy_table.py` read only `report_auto.md` and run here with the paths above.
