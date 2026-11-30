# Timeline of the experiments

Times are those recorded in the author's project log, in the commit metadata of this repository, and in the files named. The repository's own record is the only evidence
of when the freezes were made; there is no third-party registration. The design documents and the project log themselves are not part of this repository.

## Experiment 2: from design to analysis

| When | What | Source |
|:---|:---|:---|
| 2026-11-27 | Run 1 results, the supplementary analyses of Run 1 and the review comments on the earlier version were known when the Run 2 design was written. The Run 2 design (three drafts) was written, then checked twice by applying the draft rules to the Run 1 data (Section S1.3). | design Section 1.2, points 1 and 7 |
| 2026-11-27, about 20:50 | The author approved the design (third version): a headline that does not hold is rewritten as a list; Run 2 is called a robustness check against the random realization; the hash is pushed to the public repository. | design Section 12.0 |
| 2026-11-27 to 28 (night) | Simulation and analysis code written and tested; code reviews (two rounds for the simulation code and two for the analysis code); 39 definitions written after these reviews and before the freeze (Section S1.4). | design Section 13 |
| 2026-11-28 00:23 (+08:00) | Freeze: the SHA-256 of the manifest of 37 frozen files (design, simulation and analysis code, tests, inputs) was committed and pushed to the public code repository as a one-line file (commit time 2026-11-27T16:23:29Z; push recorded by GitHub 2026-11-27T16:23:30Z, from the repository's activity log read on 2026-11-30). The file contents were not public at that time. | project log |
| 2026-11-28 00:24 to 00:41 | Launch script started; regression check after the freeze passed. | project log |
| 2026-11-28 00:41 to 01:24 | Fault-free worlds (544): 544 of 544 complete. | project log, run log |
| 2026-11-28 01:24 to 04:35 | Fault worlds (102): first attempt ended at 03:15 with 9 of 10 processes complete; the second process had ended at start-up (Section S1.5); the automatic retry with the same frozen program completed it at 04:35. | project log, run log |
| 2026-11-28 about 04:40 | Analysis by the frozen analysis program (default parameters, B = 10,000, registered seed sets; overall state: ANALYSED). No parameter, threshold or list was changed. | project log |
| after the analysis | The output manifest (SHA-256 of all output files) was produced by a bookkeeping step outside the frozen program (Section S1.6). A re-computation of selected numbers by a separately written program (Section S11.3), the per-drive decomposition and the check of the innovation gate (all in Section S11) were made after Run 2 (post hoc). | project log |

SHA-256 of the freeze manifest: `c41b4ab7febf2a742d3d37aaa3b97012f11ee95a3dc33c057fe26ea6f21b71f6`; the value printed in the validity gate (Table S2.1) begins `c41b4ab7febf...`; noise-pool digest `8a6eaae3b823aac3936a7ea80937c6b26faf93365c094bba4a23d14d4db93170`. Start time recorded in the run's environment file: 2026-11-28 00:41:41.

## Commits of this repository that carry the timing evidence

| Commit | Commit time | Push recorded by GitHub (UTC) | What it holds |
|---|---|---|---|
| `0004d56` | 2026-11-28T00:23:29+08:00 | 2026-11-27T16:23:30Z | `R2_FREEZE_SHA256.txt`: SHA-256 of the manifest of the 37 files fixed for Experiment 2 (design, code, tests, inputs). Pushed before the simulation started. |
| `524e688` | 2026-11-29T13:20:29+08:00 | 2026-11-29T05:20:36Z | `R3_FREEZE_A_SHA256.txt`: first of two hash commitments for Experiment 3 (stage A). |
| `7d81cac` | 2026-11-29T14:28:39+08:00 | 2026-11-29T06:28:41Z | `R3_FREEZE_B_SHA256.txt`: second hash commitment for Experiment 3 (stage B). |

The push times are those of the activity log of the hosting repository (`gh api repos/Jadiouo/gnss-ins-outage-coverage/activity`, read on 2026-11-30; in the log each push moves the branch from the previous
commit to the next one, with no forced update: 4d99a73 -> 0004d56 -> 1a63d40 -> 524e688 -> 7d81cac). The commit times are within 7 seconds of the push times.

Commit times in git are written by the committer; the time of a push is recorded by the hosting site, not in the repository, and the article's statement about timing rests on
those three pushes. Later commits sit on top of these three; no earlier commit was rewritten.

## Experiment 1

Experiment 1 has no such record: it was exploratory, its analysis programs were checksummed only in a project log, and its simulator was not checksummed beforehand. The
analysis of the second-filter check was frozen with a manifest (`research/phase3/stage5/C5_FREEZE_MANIFEST.json`, hash recorded outside the manifest at freeze time; see
`docs/freeze_and_hashes.md`).
