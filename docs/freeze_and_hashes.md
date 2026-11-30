# Freezes and hash commitments

Before each experiment, the files that can change its result (design, simulation and analysis code, tests, inputs) were listed in a manifest with the SHA-256 of
each file; the SHA-256 of the manifest was then committed to this repository, alone, in a one-line file, and pushed before the simulation started. The files themselves
were added in later commits. None of the files of the freeze of Experiment 2 was changed after the freeze: the 32 of them that this repository ships are byte-identical to the
hashes in the manifest, and the other 5 are withheld (see below). Two files of the earlier freeze of the second-filter check (C5) were edited once, before the freeze of Experiment 2,
when the repository was first published (last section). The freeze is self-recorded: the commit and push times are the only time evidence, and there is no
third-party registration.

| Experiment | Hash file (repository root) | Commit | Content |
|---|---|---|---|
| 2 | `R2_FREEZE_SHA256.txt` | `0004d56` | SHA-256 of `research/phase3/stage6/R2_FREEZE_MANIFEST.json` (37 frozen files) |
| 3, stage A | `R3_FREEZE_A_SHA256.txt` | `524e688` | SHA-256 of the list of files fixed for the first stage of Experiment 3 |
| 3, stage B | `R3_FREEZE_B_SHA256.txt` | `7d81cac` | SHA-256 of the list of files fixed for the second stage of Experiment 3 |

Experiment 3 (in the file names of the freeze: the third run) is not valid by its own negative control (Section 5.2 of the article). Only the two hash files are public; the
design, the manifests and the per-run summaries of Experiment 3 are not in this repository (the article says that the summaries are available on request).

## Verifying the freeze of Experiment 2

```bash
git log --format='%h %cI %s' -- R2_FREEZE_SHA256.txt        # the commit that holds the hash and its commit time
cat R2_FREEZE_SHA256.txt                                     # date, tag, hash
sha256sum research/phase3/stage6/R2_FREEZE_MANIFEST.json     # must print the same hash
python -I scripts/verify_r2_manifest.py                      # the manifest hash, then each of its 37 entries
```

`verify_r2_manifest.py` prints one line per entry: `OK` (the file is present and has the frozen hash), `ABSENT` (listed in the manifest, not shipped; the reason is printed),
or `MISMATCH` (a real problem). Expected result in this repository: 32 entries `OK`, 5 `ABSENT`; exit code 1 (0 only if all 37 are `OK`; 2 for a mismatch or an undocumented absence).

* The 32 `OK` entries are the code, tests and output-format description of Experiment 2, the earlier analyses that it reuses, `pyproject.toml`, and two input files
  (`runs/r_est_20261024/R_table.csv`, `runs/c2_supp_20261030/toff.json`). They are byte-identical to the frozen files. They stay at their original paths because the frozen
  code reads them there; for the same reason the manifests stay under `research/phase3/`.
* The 5 `ABSENT` entries are the frozen design document (`R2_DESIGN.md`), the regression reference (`r2_regress_ref.json`), and three per-run result files of Experiment 1
  (`results.jsonl`, per-run derived data). The hash list shows that they existed in that form when the manifest was made; it does not let anyone read them.
* The manifest also records the SHA-256 of the C5 manifest (checked by the script), the SHA-256 of the C3 manifest and the digest of the noise pool (not checkable here: they need
  files that are not released), the package versions, and the seed sets.

What the freeze does not show: it does not show that the analysis read the unreleased inputs and no others, and it does not cover the post hoc analyses
(`scripts/r2_posthoc_*.py`), which were written after the results of Experiment 2 were seen and are labelled as such in the article.

## Output manifest of Experiment 2

`results/exp2/R2_OUTPUT_MANIFEST_anonymised.json` lists the SHA-256 of every file that the simulation and the analysis wrote (2,609 files, 2.19 GB). It was written after the
analysis by a bookkeeping step outside the frozen code. The names of the world files carry the trajectory name in the original; here the 17 names are replaced by `T01` to
`T17` and the hash values are those of the original files. The shipped `result_r2.json` and `report_r2.md` have the same replacement, so their hashes differ from the entries.

## Freeze of the second-filter check (C5)

```bash
python -I scripts/verify_manifest.py
```

`research/phase3/stage5/C5_FREEZE_MANIFEST.json` lists the SHA-256 of the 26 files that can change a stage-1 result of the second-filter check and a digest of the noise pool; the
SHA-256 of the manifest itself was recorded outside the manifest at freeze time (`427187d7261b7bacc608f4bd3d3416b8b2498f678a6657562b46cc6eb6f2561d`). Expected result: 23 entries
`OK`, 2 `EDITED`, 1 `ABSENT`; exit code 1. The two `EDITED` files are the design document of the check (`research/phase3/stage5/C5_DESIGN.md`) and `scripts/c5_build_kernel.py`.
They differ from the frozen hashes because they were edited once, when this repository was first published (commit `e6421f3`, 2026-11-27, after the stage-1 run of the check in
`results/c5_second_filter/c5_stage1_20261107` and before the freeze of Experiment 2): in the design document a Kaggle account name was replaced by `YOUR_KAGGLE_USERNAME` and a
local path prefix was removed from a command (lines 184 to 187), and in the script the Kaggle account name in line 11 was replaced in the same way. Nothing else differs. The
frozen hashes of the two files cannot be checked, so `verify_manifest.py` checks instead that each file equals the version that was published in `e6421f3` (the SHA-256 of that
version is written in the script).
