# Run 2: which numbers of the article depend on files that are not released

Applies to the article's Run 2 numbers (draft 10). The manuscript and its supplement are not in this repository, so the table
names each number by its place in the article, not by a line number. The earlier ledger of this repository
(`docs/claims_ledger_A.md`) belongs to the first round (Run 1) and to the earlier version of the article; it has not been rewritten for draft 10.

The per-run result files (`worlds/*.jsonl`), the per-epoch series and fork files (`*.npz`) of Run 2, and the per-run files of
Run 1 are not released. Consequences:

1. **Every Run 2 number of the article's text and of Tables 4, 5 and 6 can be checked by copying it from `runs/r2_formal_20261128/report_r2.md`
   or `result_r2.json`, but cannot be recomputed from the released files**, because the report is computed from the per-run files.
   The unrounded values behind a rounded number (for example the 0.16 and 0.66 of the abstract, or 0.402 in Section 4.1) are in
   `result_r2.json`, not in the report text. These two files are byte-identical to the files the analysis wrote (their SHA-256 values are in
   `runs/r2_formal_20261128/R2_OUTPUT_MANIFEST.json`). They include the table of false-alarm rates by drive (Section 6.1 of the report, key
   `fa_per_drive` of the result file), where the three highest per-drive rates quoted in the article (0.56, 0.31, 0.125) can be found.
2. **Run 1 values** (0.923, 1.265, 0.061 and 1.050, 0.15, 0.41, the four Run 1 drives with false alarms, 0.97 against 0.00 of the
   second filter) are copied from the Run 1 aggregate reports of this repository or from the Run 1 columns of `report_r2.md`.
   They cannot be recomputed without the Run 1 per-run file `results_formal.jsonl`.
3. The numbers below are not in the Run 2 report, or need more than the report.

| Number in the article | Where it comes from | Can an outsider recompute it? | Reason |
|---|---|---|---|
| 37 (the hash list covers 37 frozen files) | `research/phase3/stage6/R2_FREEZE_MANIFEST.json`, key `files` | yes | count the entries; `python -I scripts/verify_r2_manifest.py` |
| 2026-11-27T16:23:29Z (commit time) and 2026-11-27T16:23:30Z (GitHub push record) | commit `0004d56`, committer date 2026-11-28T00:23:29+08:00; the record that GitHub holds of the push | the commit time: yes; the push time: no | `git log -1 --format=%cI 0004d56` gives the commit time. The time at which GitHub received the push (16:23:30Z) is a record on GitHub and cannot be recomputed from the repository |
| c41b4ab7...71f6 (the hash) | SHA-256 of `R2_FREEZE_MANIFEST.json`; the one-line file `R2_FREEZE_SHA256.txt` | yes | `sha256sum research/phase3/stage6/R2_FREEZE_MANIFEST.json` |
| 18 (comparisons listed in Online Resource 1, Table S12.1) | the supplement, Table S12.1 | copy-check only | the supplement is not released; the 38 comparisons of each row need the per-run files of both runs |
| 1.3% of position updates skipped by the innovation gate | `runs/r2_posthoc_20261128/gate_rejections.txt` (rows base, delay:0.5, biasdrift:6, :16, gap:2, :4: 0.0129 to 0.0131) | copy-check only | the script `scripts/r2_posthoc_gate.py` is released; it reads `stats.n_upd` and `stats.n_rej` of every calibrated-R, gate-on run of the 102 fault worlds (per-run records, not released) |
| 16.7% (lever arm 16 m) and 43.0% (R ratio 1/16) skipped | the same file, rows `lever:16` and `rscale:4` | copy-check only | same reason |
| 3 of the 17 trajectories supply 89% of the mean shift at Q ratio 0.3; the median of the other 14 is about +0.01 | `runs/r2_posthoc_20261128/per_drive_concentration.txt` (drive-independent summaries: shares, medians) | copy-check only | the per-drive means behind it are a per-trajectory table and are not released; they need the per-run records |
| 11 recording dates (of the 17 drives) | the drive names (`2020-05-14-US-MTV-1` and so on; the constant `DRIVES` in `src/coast/r2_analysis.py`, `runs/c2_supp_20261030/toff.json`, `R2_OUTPUT_MANIFEST.json`) | yes | count the distinct dates in the drive names |
| 79 of the 102 Run 2 fault worlds share their (drive, noise day) pair with a Run 1 fault world | calculation made before the run, from the donor rule `make_world` in `src/coast/c2.py` (noise day = (crc32(drive) + seed) mod number of days), the seeds of both runs and the number of noise days of each drive | no | the number of noise days of each drive (7 or 8) comes from the noise pool and the design document, which are not released |
| the noise day explains 81% (80 to 86%) of the variance of the run-mean NIS between fault-free runs | calculation made during the design review, on Run 1 data | no | needs the Run 1 per-run file; the review script is not released |
| independent re-computation of selected Run 2 numbers (Online Resource 1, S11.3) | a second program that used only the per-run records | no | the program and the per-run records are not released; it confirmed values that are in `report_r2.md` and `result_r2.json` |

What an outsider can do with the released files: check each Run 2 result of the article against the report and result file;
rebuild all nine figures of draft 10 from the result file (`python -I paper_A/make_figs_A_v10.py`; the output was compared with the
figures of the draft and is pixel-identical); run the unit tests of the code that do not need a withheld file; verify the freeze
manifest and its 32 shipped entries (`scripts/verify_r2_manifest.py`). What an outsider cannot do: rerun the simulation (it needs the
2020 drives and the noise pool, which is not redistributed), recompute any Run 2 or Run 1 aggregate from the per-run records, or
rebuild the supplement tables (`paper_A/make_supp_tables_A_v10.py` also reads the supplement of the earlier version, the per-drive
values of the post hoc decomposition, the frozen design and the environment file, none of which is released; in a clean clone it stops at the first of them, the supplement of the earlier version).
