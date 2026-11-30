# C5 Design: Paper A Second Filter, Stage 1 (b1 and the HPHᵀ/R_p Measurement), Final Version

> English translation of `C5_DESIGN.md`. The original is a frozen file (its SHA-256 is in the freeze manifest in this directory); the public copy differs from the frozen one only by the two redactions described in `docs/freeze_and_hashes.md`, and this translation is not part of the freeze. Run 1, 2 and 3 (R1, R2, R3) are Experiments 1, 2 and 3 of the article. Where the two differ, the original is authoritative.

Date: 2026-11-06. Status: **code and tests complete, not yet frozen.** Freezing, opening the kernel, and running the formal seeds all wait for the author's confirmation (§11).
Basis: `SECOND_FILTER_PLAN_v2.md` (below, v2), `white_review_20261106.md` (round 1, M1–M6), `white_review_round2_20261106.md` (round 2, M-A to M-D, S1–S8; below, R2).
When this document was written, **no b1 output of any formal seed (1000–1011) had been run**, no third-party code had been downloaded, and nothing had been sent to Kaggle. Implementation progress and verification are in `implementation_notes_20261106.md`.
Stage 2 (KF-GINS) is outside the scope of this document; only the GO / NO-GO rule of §6 is kept.

Labeling convention: "fact" = obtained by reading the code or from an actual run; "inference" = reasoning, not measured in the real pipeline; "not found" = looked for and not found.

## 1. What is to be answered

The conclusion of A (some faults destroy the outage coverage at T = 10 and 30 s without position NIS seeing it) was measured on **one** filter. Stage 1 uses the same simulator, the same frozen initialization and the same `c2.run_filter`, and changes only one thing: **the Doppler velocity update is removed (b1)**. It answers two questions:

1. Do the harm side and the visibility side still hold in b1? (the mechanical decisions of §4 and §5)
2. Do A's filter and b1's ρ = tr[(HPHᵀ)_EN] / tr[(R_p)_EN] support the claim that "the velocity update makes position NIS insensitive to slow drifts"? (§5.4)

Name: the manuscript and §8 call b1 a "**structural sensitivity check**", not an "independent replication" (R2 S7).

## 2. Implementation (fact, tested)

- `src/coast/c5_b1.py`: `LogEKF(EKF)` (behavior bit-identical to `EKF`; it additionally records ρ before each **executed** position update); with `vel_update=False` the velocity update (the update whose design matrix has nonzero entries in columns 3–5) is skipped outright, which is b1; `patched_ekf()` temporarily replaces `c2.EKF` (the same approach as `c2.transposed_alignment`), **without changing `c2.py`, `ekf.py`, `initialize.py`, `inject.py`, or the 24 files frozen in C3**. `EKF.copy()` builds the base class, so filters that only propagate inside a fork are not affected.
- b1 still uses the Doppler velocity for initialization (`init_hybrid`) and for the initial EKF velocity (`Vm[ib]`); only the later updates are removed (R2 §5 point 2; disclosure in §8).
- ρ is recorded only for position updates that were **actually executed** (an update skipped by the innovation gate never calls `EKF.update`, and `run_filter` neither copies nor changes it). R2 M-D 4 recommended including the skipped ones; this cannot be done, so it is a **deviation**; mitigation: each cell also stores `n_rej`. Warm-up cut = after warm-up (`nprop ≥ 120 s × 50 Hz`, equivalent to `t ≥ t(init)+120 s`, differing by at most one sample).
- The noise pool is always converted to float32 before use (the same as the bundle of the C2 formal Kaggle run). **Fact**: without the conversion, the local values differ from the values stored by C2 by about 1e-7; with it, by 1e-11 (§9).
- Worlds, seeds, `donor_rule="balanced"` and `choose_offset` are the same as in C2; `choose_offset` is computed once per drive per process (it depends only on the drive, and the result equals the per-world recomputation of `c2.run_world`; R2 §4 minor correction 1).
- Every cell has the R setting `cal` (rv = 1, gate open); the R×1.5, ×4 and Q×0.3 of the fault cells are **faults** (rscale, qscale), not R settings.

## 3. Cells, seeds, worlds

| Item | Content |
|---|---|
| Worlds | 17 drives × seeds 1000–1005 = 102 fault worlds (the same batch as A); baseline-only worlds 1006–1011 (102, b1 baseline only) |
| b1 cells (14) | baseline; delay 0.5; bias k = 1, 3, 6, 16; gap 0.5, 1, 2, 4 s; Q×0.3; R×1.5, ×4; lever 8 m |
| A's filter (5, only for ρ and the regression) | baseline; bias k = 6, 16; gap 2, 4 s. Δ reuses the frozen C2 results, not redone |
| Not done | Q×0.1, delay 0.1–0.3, offset, colorR, transpose, yaw90 (uninformative about the mechanism); extension of b1 to all 38 levels (76 assignments) (v2 §9, not adopted by default) |
| Seeds for smoke / regression | Smoke: the 5000 series (not in 1000–1011). Regression: the seed 1006 of the baseline-only worlds stored by C2, running only **A's** filter (see §9 deviation 1) |
| Not run | P2 of v2 §2.4 (seeds 2000, 2001, fault-free baselines) and P3 (R×4 etc. on 3 drives): v2 only "allowed" them, and R2 M-A moved the source of V3 and h to 12 fault-free seeds, so P2 is no longer needed; P3 is checked with V1/V2 of §5.2 on the formal data |

Family: Holm m = 13 = 9 core points + delay 0.5 @10/@30 + Q×0.3 @10/@30. Core points: bias k=3@30, k=6@10/@30, k=16@10/@30; gap 2 s@10/@30, 4 s@10/@30.

## 4. Thresholds (all in `c5_analysis.TH`; the freeze manifest includes that file)

| Item | Value | Notes |
|---|---|---|
| Harmful | Δ_T ≤ −0.10 (drive mean, paired with b1's own same-world baseline) | equality goes to the harmful side (U) |
| Test | `c2_analysis.break_test` (one-sided t, df = n_drive − 1) + `holm`, α = 0.05, m = 13 | reused from C2 |
| Invisible | one-sided 95% **upper bound < 0.4** of the drive-clustered bootstrap (2,000 resamples, fixed seed 20261106) of the detection power of the paired two-sided NIS check | an upper bound of exactly 0.4 goes to H-D. The detection power is at run level and independent of T; window: `bias` for bias drift, `init` for the others |
| Detection threshold | differences of same-drive seed pairs over b1's 12 fault-free seeds (in-cell baselines 1000–1005 + baseline-only 1006–1011), 2.5% on each side | R2 S2 adopted (the same population as A's 0.870) |
| G1 informativeness gate | half-width h = `calibrate_pairs(…)["nis"]["hi"]`, each of the init and bias windows ≤ 1.5 × 0.870 = 1.305 (equality passes) | R2 M-D 1; P2 is no longer used |
| V1a | R×4: Δ_30 ≤ −0.10 and detection power ≥ 0.4 | point estimate (drive average) |
| V1b | R×1.5: detection power ≥ 0.8 | point estimate |
| V1c | lever 8 m: detection power ≥ 0.25 | point estimate; failure does not make the run invalid, but caps the verdict at P4 |
| V2 | Q×0.3: Δ_30 ≤ −0.10 | point estimate |
| V3 | (a) b1 and C2 have **identical** `init.accepted` for every world of the same (drive, seed), and b1's pass rate ∈ [0.95, 1.00]; (b) over the 12 fault-free seeds (204 runs): T=30 coverage ∈ [0.70, 0.99], mean NIS ∈ [0.3, 3.0], split-half false alarms (one-sided and two-sided, each) ∈ [0.02, 0.10] | R2 M-A; the split-half procedure is the same as `scripts/c2_analyze.py:92-101`. A's values: coverage 0.923, NIS 1.27, false alarms 0.041 / 0.059 |
| REG regression | §7 | replaces v2's "P1 regression bit-identical" |
| Replicate | n_HI ≥ 7 and bias H-I ≥ 4/5, gap H-I ≥ 3/4, and V1c passes | newly set (v2) |
| Not replicate | n_N ≥ 5 | newly set (v2) |
| Partial | P4: V1c fails or n_G ≥ 3; P1: not P4 and n_harm ≥ 7 and n_HD ≥ 2 (n_harm = n_HI+n_HD+n_G); P2: the rest. **P3 deleted** | R2 M-C; 7, 2, 3 newly set (§8) |
| ρ mechanism threshold | ρ_A ≤ 0.15, ρ_b1 ≥ 0.25, ρ_b1/ρ_A ≥ 2 (equality passes; NaN fails) | newly set (v2) |

### 4.1 State of a point (mechanical, G1 judged first)

Holm rejects and G1 fails → **G**; Holm rejects, G1 passes, upper bound < 0.4 → **H-I**; Holm rejects, G1 passes, upper bound ≥ 0.4 → **H-D**; not rejected and point estimate ≤ −0.10 → **U**; otherwise **N**. The five states are mutually exclusive and exhaustive (`classify_point`; the tests enumerate all booleans and boundaries).

## 5. Verdict (`c5_analysis.decide` / `stage2`, computed mechanically by `c5_analyze.py`, no human judgment)

### 5.1 Completeness gate (before everything else)
Analysis set = the worlds whose same-world b1 baseline passes the frozen initialization gate (A3). If the grid is incomplete (the number of drives, the seeds, missing worlds, any cell missing within the analysis set, or any of A's 5 cells missing) → verdict **INCOMPLETE**; no verdict is given, and stage 2 is always NO-GO (undecidable); no re-run with tuning is allowed. A failed initialization record counts as "present" (that cell of that world is not analyzed, the same as in C2).

### 5.2 Order of verdicts
1. **INVALID**: any of V1a, V1b, V2, V3, REG fails (no re-run with tuning).
2. **REPLICATE (replication)**: see §4. If the structural conditions hold but V1c fails → fall through to P4; "replication" must not be written.
3. **NOT_REPLICATE (non-replication)**: n_N ≥ 5. Over the 9 points, 7 + 5 > 9, so it cannot hold at the same time as replication (the tests enumerate 126 × 70 × 2 combinations: each lands in exactly one cell).
4. Partial: **P4** (V1c fails or n_G ≥ 3) > **P1** (n_harm ≥ 7 and n_HD ≥ 2) > **P2** (the rest).

### 5.3 Boundaries (all pinned down by tests)
Δ = −0.10 goes to U; upper bound = 0.4 goes to H-D; h = 1.305 passes, 1.3051 fails; n_HI = 7 (bias 4, gap 3) = replication; n_N = 5 = non-replication; n_G = 3 = P4; n_harm = 7 and n_HD = 2 = P1, n_harm = 6 or n_HD = 1 → P2; the three ρ conditions pass at equality.

### 5.4 Stage 2 (KF-GINS) GO / NO-GO (applied mechanically, R2 S3 adopted)

| Stage 1 result | Stage 2 |
|---|---|
| INVALID, INCOMPLETE | NO-GO (fix the code error; whether to re-freeze is the author's decision; the thresholds are not changed) |
| REPLICATE | GO (the position-update configuration is not the main cause; the remaining problem is that the filter is "self-written") |
| NOT_REPLICATE | **GO** (R2 S3: the disappearance of the harm side needs third-party evidence; the ρ conditions explain the visibility, not the disappearance of the harm, so the ρ rule is not applied) |
| P2, P4 | GO (stage 1 has not ruled out independence from the structure) |
| P1 and the three ρ conditions hold | NO-GO (the mechanism has been measured; inference: KF-GINS also uses only position updates, so it is expected to repeat b1) |
| P1 but the ρ conditions do not hold | GO (the mechanism is not pinned down) |

The author may overturn a NO-GO; this must be written into the progress file and disclosed in the manuscript. A row is added to the quadrant table of stage 2 (v2 §7) (R2 S3): when b1 ∈ {P2, P4}, only KF-GINS's own verdict is reported, and no mechanism attribution may be made.

## 6. Pre-specified predictions (written before any stage 1 fault-cell output; inference)

- The predictions were written before the trial run: ρ_A ≈ 0.09, ρ_b1 ≈ 0.31 (an internal reviewer's one-dimensional three-state toy model, not a measurement). **The prediction numbers are not changed afterwards.** The trial-run values are in §8 point 4.
- In b1, bias k = 16 (possibly k = 6) changes from H-I to H-D; b1 is judged P1 (the P1 definition of this design is exactly the one that R2 M-C set in order to accommodate this prediction, §8 point 6).
- gap 2 s and k = 3@30 remain mostly H-I in b1.
- If b1 is judged P1 and the ρ thresholds hold, §5.4 judges stage 2 NO-GO.

## 7. Regression test (M-B) and smoke test

- **Same process (bit-identical)**: on the same world, the `stats`, `stats_win` and `fork_arr` of the unpatched `c2.run_filter` and of `patched_ekf(vel_update=True)` are bit-identical (done both in pytest and inside the kernel).
- **Against the values stored by C2 (tolerance)**: recompute with C2's baseline-only worlds (the first 3 drives in sorted order, seed 1006, A's filter, `cal` baseline): the coverage metrics for every T are equal one by one, and `n_upd` and `n_rej` are equal; `nis_mean` and all fork `err*` and `nees*` columns have a relative difference ≤ **1e-9**; the `choose_offset` result equals the stored `t_off`. The reference values are in `c5_regress_ref.json` (produced by `scripts/c5_freeze.py --make-regress-ref` from the frozen C2 output, and listed in the manifest).
- The kernel first runs `tests/test_c5_b1.py` and the regression; any failure causes `sys.exit` and **no cell is run**; the formal mode of `c5_run.py` additionally refuses to run (when the sha256 in the manifest or the noise-pool digest does not match, or when the seed is not a pre-specified one). C2's kernel once had 4 failing tests that were recorded but did not block the run; here they block it.
- Smoke: one drive, one cell (baseline, once for A and once for b1), seed 5000; `--mode smoke` refuses the seeds 1000–1011.

## 8. Disclosure paragraph (as it actually happened, for §4 of the manuscript and the supplement)

1. **Timing**: the thresholds and criteria were set by the author and Claude **after A's results had been seen** and **before** any output of the second filter appeared. It must not be written as "before seeing the results" without this qualification.
2. **Chosen according to A's results**: the 9 core points are taken from the stable H-I assignments of the two groups bias drift and IMU gap in A's Table G (not all stable H-I assignments; the stable H-I assignments of Q too small, delay and offset are not among the core points). The classification of Table G (cutoff −0.10, 0.4, the 18-group sensitivity) is itself post hoc. The numbers 7, 4, 3, 5, 0.25, 0.15, 0.25, 1.5 times, and the n_HD ≥ 2, n_G ≥ 3, n_harm ≥ 7 newly added by R2, are likewise numbers chosen according to A or to the prediction.
3. **76 assignments**: A has 76 assignments in all; b1 covers only a subset of them, 13 levels × 2 values of T = 26 assignments; the manuscript must list all 76 and mark which of them have runs of the second filter, and must not imply that those not run were tested. **Excluded**: the 28 boundary assignments; the two headline groups Q too small and delay are not in the core criteria. "Replication" covers only the points of the two groups bias drift and IMU gap where A's evidence is strongest; it must not be written that "the second filter replicated A's conclusion".
4. **The reviewer of round 2 has seen trial-run values**: the reviewer ran the **baselines** (fault-free cells) of A and b1 on 3 drives with seed 5000 (not in any planned seed set) and obtained ρ_A ≈ 0.092, ρ_b1 ≈ 0.61 (about twice the toy prediction of 0.31); baseline coverage 0.84–1.00, NIS 1.0–1.7, inside the V3 ranges. These numbers had been seen by the author and Claude before this version was finalized. **The ρ thresholds (0.15, 0.25, 2) were set before that trial run and were not adjusted because of it.**
   - My (Claude's, the writer of this document) assessment: no threshold was adjusted; but two points must be stated explicitly. (i) The trial values (0.092 / 0.61 / ratio about 6.6) leave a large margin to the ρ thresholds, so the three ρ conditions will almost certainly hold on the real pipeline, which makes them a "sanity check" rather than a strict test; if the author wants a discriminating ρ threshold, it must be tightened before the freeze, and that would be a new threshold set after seeing the trial values, which must be disclosed in the same way (§11 question 2). (ii) The coverage and NIS ranges of V3 were set according to A's values (and include the b1 trial values); they are not independent priors.
   - In this implementation's smoke run (seed 5000, drive 0, baseline) I read only the elapsed time, the number of updates (including n_rej), whether initialization passed, and the window offset; **I did not read the values of ρ, NIS or coverage**.
5. **Same batch of worlds**: seeds 1000–1005 are the same as in A, so the noise-day effect (89% of the variance of the mean NIS comes from the noise day) is inherited; this is "same worlds, different filter", not an independent replication, and it does not cover the simulator. b1 still initializes with the Doppler velocity.
6. **Decisions of this version (after R2) set according to the prediction or A's results**: P1's n_harm ≥ 7 and n_HD ≥ 2 were set so that the pre-specified prediction (k = 16 becomes H-D, the rest H-I → 7 H-I + 2 H-D) falls in P1 (outcome-aware). The interval [0.95, 1.00] of the V3 initialization pass rate was changed after it was known that all 204 baseline worlds of A passed.
7. **Writer and executor**: the plan, the adapter and the analysis were written and executed by Claude; the freeze is **self-recorded, with no third-party timestamp** (the same as `draft_A_v7.md:84`).
8. **Code changes after the pilot / smoke test**: any code change after the freeze must record the hash, the reason, and the baseline metrics before and after (R2 S7); change before the freeze: the regression found that the noise pool must be converted to float32 to match the values stored by C2 (local 1e-7 → 1e-11); this was folded into `c5_b1.pool_from_arrays` and is not a threshold adjustment.
9. **Scope of ρ**: it includes only position updates that were actually executed (§2); it uses only the baseline cells (one value each for A and b1: median within the run → median within the drive → median across drives, restricted to the analysis set, using the baseline cells of 1000–1005). The ρ of the other cells is descriptive only.

## 9. Handling of R2 and v2

### 9.1 Must-fix items (all implemented)

| Item | Implementation |
|---|---|
| M-A V3 | See §4. Initialization is changed to a world-by-world comparison with C2 + a pass rate of [0.95, 1.00]; the other three items keep their original values and are now computed on the 12 fault-free seeds (204 runs) with A's procedure |
| M-B regression | See §7 |
| M-C partial replication | See §4–§5; P3 deleted, G1 judged first, the table of §5.4 |
| M-D ambiguities | h of G1: `calibrate_pairs(win=…)["nis"]["hi"]` + 12 seeds; upper bound: `upper95`, 2,000 resamples, seed 20261106; V1a/b/c and V2 use point estimates; ρ uses only the baseline cells (for the deviation on including / excluding the updates skipped by the gate, see §2); detection threshold from 12 seeds |

### 9.2 The 8 recommendations (S1–S8)

| Item | Handling |
|---|---|
| S1 residual wording | Adopted: the title of this document and §6 say "after A's results, before the output of the second filter"; the core points are written as "A's stable H-I in the two groups bias drift and IMU gap" (§8) |
| S2 population of the detection threshold | Adopted: 12 fault-free seeds |
| S3 non-replicate row in §5 / added row in §7 | Adopted: non-replicate → GO; for the added row see the end of §5.4 |
| S4 pre-specified predictions | Adopted: keep 0.31 and note the trial-run values; the prediction is not changed |
| S5 manifest scope | Adopted: `c5_freeze.FILES` contains `c2.py`, `c2_analysis.py`, `ekf.py`, `synth.py`, `initialize.py`, `resamp.py`, `rtable.py`, `gsdc.py`, `delay.py`, `wls.py`, `models.py`, `paths.py`, all C5 files, `R_table.csv`, the regression reference, and this design file; the noise pool enters the manifest as a digest (the sha256 of the float32 content; a file hash is not used because the zip container is not deterministic) |
| S6 mechanical V4 check of stage 2 | **Not adopted in this stage**: V4 belongs to stage 2 and will be added when stage 2 is frozen separately (R2 also marks it as not blocking this freeze) |
| S7 disclosure supplement | Adopted: §8 points 4, 5, 6, 8; b1 is called a "structural sensitivity check" |
| S8 unit tests | Adopted: S1–S10 of R2 §2.2 are all written as tests (`tests/test_c5_b1.py`), including exhaustive ones; inside the kernel they are a must-pass gate |

### 9.3 Deviations from the plan

1. **Seed of the regression**: R2 M-B (c) says "3 drives × seed 2000", but the outputs stored by C2 cover only the seeds 1000–1011, so for seed 2000 there are no stored values to compare against. Seed 1006 (baseline-only worlds), the first 3 drives in sorted order, and only A's filter are used instead (no b1 output, so no b1 result is leaked).
2. **Excluding the updates skipped by the gate from ρ** cannot be done (§2).
3. **Fork files are not stored** (C2 stored them): the C5 analysis does not use them, which saves space; the regression compares in memory.
4. **The P2 and P3 pilots are not run** (§3).
5. **The descriptive sensitivity** covers only 9 groups (harm × visibility, pooled threshold), without the other half within the noise day (A's Table G has 18 groups).

## 10. Cost and platform

**Measured** (local machine, Python 3.12.3, numpy 1.26.4, machine under heavy load; smoke: drive 0, seed 5000, baseline cell, single process): prepare (faulted data + `init_hybrid`) 0.3 s; one `run_filter` (including forks) 6.8 s (the same for A and b1); the whole work of a world (including `make_world` and `choose_offset`) 17 s, 2 cells; from this, `make_world` + `choose_offset` is estimated at about 3 s.

**Estimated Kaggle CPU** (inference): C2 measured a single filter run on Kaggle at 16.5 s (`C2_DESIGN.md` §12.8), versus 6.8 s locally → a ratio of about 2.4 (the local machine is faster than Kaggle; the ratio includes the local load at that time, so it is uncertain).

| Item | Core-seconds / world | Worlds | Core-hours |
|---|---|---|---|
| Fault worlds: 19 filter runs + 14 prepares + world construction = 19 × 16.5 + 14 × 0.7 + 7 | ≈ 331 | 102 | ≈ 9.4 |
| baseline-only: 1 filter run + prepare + world construction | ≈ 24 | 102 | ≈ 0.7 |
| Total | | | **≈ 10.1** (v2 estimated 12.8); wall clock with 4 workers **≈ 2.5 h** (v2 estimated 3.2 h) |

Only the baseline cell was measured cell by cell; the extra cost of `impose_*` in the fault cells was not measured (inference: the same order as prepare, negligible). The peak memory of a single worker was not measured. Local estimate (not recommended): ≈ 4.2 core-hours.

**Platform: Kaggle CPU (private, offline, no GPU).** Reasons: (1) the work is a sequential filter with small 15×15 matrices at every step, with no batchable dimension; moving it to a GPU would need a rewrite and would break the numerical correspondence with A's filter, so there is no GPU gain (the `gpu-center` encouragement to "let the GPU share the CPU load" does not apply here); (2) the local RAM / swap is tight (`status.sh` on 2026-11-06: swap 7.4 / 8 GiB), and a long run with 4 workers would affect the user's programs; (3) the values stored by C2 were computed on Kaggle (Python 3.13), so the 1e-9 regression tolerance is most certain to hold on the same platform; (4) the existing kernel build flow (`c2_build_kernel.py`) and the GSDC 2020 development-set mount can be reused directly; Modal and Colab would need a new image or a data mount and have no additional benefit. A single kernel takes about 2.5 h, far below the 12 h limit.
`scripts/c5_build_kernel.py` only writes `kernel.py` and `kernel-metadata.json` (`is_private: true`, `enable_internet: false`, `enable_gpu: false`, `competition_sources: []`), and **there are no credentials in the code**; the token is used from `~/.kaggle` only when the author manually runs `kaggle kernels push`. A test checks that the template contains no credential wording and no URL.

## 11. To be confirmed by the author before the run (written, not executed)

1. Freeze only after agreeing to this document (including the disclosure of §8 and the deviations of §9.3).
2. **Whether to tighten the ρ thresholds** (§8 point 4 (i)): the default is not to tighten (thresholds are not changed because of numbers that have been seen).
3. The external timestamp of the freeze (v2 §9 question 2): the default is self-recorded, disclosed as it is.
4. Whether to include more of the 76 assignments in b1 (end of v2 §9): the default is no.

The commands after confirmation (**not yet executed**; paths relative to the project root):

```bash
# 1. Freeze: write the manifest (prints its sha256 and the noise-pool digest), then git commit + annotated tag by hand
python -I scripts/c5_freeze.py --confirmed-by-author
#    Record the printed sha256 in research/phase3/stage4/PROGRESS.md, then git add / commit / git tag -a c5-stage1-freeze
# 2. Build the kernel (writes kernel.py and kernel-metadata.json, does not push)
python -I scripts/c5_build_kernel.py runs/c5_stage1_20261107/k --slug coast-c5-stage1 --manifest-sha <sha256 of step 1>
# 3. Push (private, offline; uses the token in ~/.kaggle, no credentials in the files)
kaggle kernels push -p runs/c5_stage1_20261107/k
kaggle kernels status YOUR_KAGGLE_USERNAME/coast-c5-stage1
kaggle kernels output YOUR_KAGGLE_USERNAME/coast-c5-stage1 -p runs/c5_stage1_20261107/out
# 4. Analysis (mechanical verdict; outputs report.md and result.json)
python -I scripts/c5_analyze.py --formal runs/c5_stage1_20261107/out/c5_formal/results.jsonl --baseline runs/c5_stage1_20261107/out/c5_baseline/results.jsonl \
   --c2 runs/c2_formal_20261025/merged/results_formal.jsonl runs/c2_formal_20261025/merged/results_base.jsonl \
   --regress runs/c5_stage1_20261107/out/c5_regress/regress.json --out runs/c5_stage1_20261107/report.md --json runs/c5_stage1_20261107/result.json
```

Test command (local, passed): `python3 -m pytest -q -p no:cacheprovider -p no:metadata tests/test_c5_b1.py` (`-p no:metadata` because the pytest-metadata plugin in the local user site has a `None.startswith` incompatibility, unrelated to this project).

## 12. Risks and unknowns

| Item | Status |
|---|---|
| Kaggle wall clock 2.5 h, core-hours 10.1 | inference (local measurement × the C2 ratio) |
| Per-cell time of the fault cells | not measured |
| b1's baseline coverage may be worse than A's, producing a ceiling | paired against its own baseline; the V3 check covers the range |
| The toy value and the trial value of ρ differ by a factor of two | disclosed; whether to tighten the thresholds awaits the author |
| The shared simulator and initialization limit the scope of the conclusion | limited in §8 |
| The second filter on real data | out of scope |
