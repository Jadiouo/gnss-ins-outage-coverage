POST HOC — not part of C2 §12 preregistration

# C2: does NIS see these faults when the velocity innovation is included? (review item M1, 2026-10-31)

Answers the question whether 'NIS cannot see offset / delay / gap / slow bias' is only a consequence of `inject.py` / the C2 runs using the 2-D horizontal POSITION innovation. Seen-after-the-fact; no p-values; no change to F1/F2. Inferences are marked (inference). Scripts: scripts/c2_velnis.py, c2_velnis_lib.py, c2_velnis_analyze.py; raw runs/c2_velnis_20261031/out/results.jsonl (not for git).

## Design and definitions

- Same worlds, thresholds and rule as the full-scale detector analysis (runs/c2_detectors_20261031): 17 drives x fault seeds 1000-1005, all 38 grid levels + same-world baseline, baseline seeds 1006-1011 for thresholds, R = cal, gate on, binned resampler, regular synthetic IMU, no forks. 4080 cells. Threshold = pooled within-drive seed-pair differences of the 12 fault-free seeds, 2.5 % per tail (two-sided, primary); paired power = share of (fault - same-world baseline) differences beyond it; drive mean over 6 seeds, 95 % drive-cluster bootstrap CI. Exactly 0 = undetectable at this threshold, not 'no effect'.
- The statistics are computed in an own copy of the filter loop (scripts/c2_velnis_lib.py::run_filter_vel; src/coast untouched) with the identical order of operations, over the same accepted post-burn-in updates as all earlier C2 detectors (window 'init' = init + 120 s; 'bias' = after the ramp, used for biasdrift).
- pos NIS: 2-D position innovation z[:2], S[:2,:2] -- the registered statistic, unchanged.
- (v) velocity NIS, 2-D: zv = V_gnss - v, Sv = Hv P Hv' + Rv. The filter updates SEQUENTIALLY (position, then velocity), and (v) is formed at the point where the filter itself forms the velocity innovation, i.e. with the state and covariance AFTER the position update and BEFORE the velocity update. So it is the velocity innovation conditional on the position measurement of the same epoch (a rejected position update leaves the state untouched; such epochs are not recorded, as for pos NIS).
- (pv) joint NIS, 4-D: stacked [east, north position innovation; east, north velocity innovation], both taken BEFORE the position update, S = H P- H' + blockdiag(Rp[:2,:2], Rv), H = [Hp[:2]; Hv].
- (choice) Choice of (pv): I use the true joint statistic (both innovations from the prior) rather than pos NIS + (v). Reason: it is the statistic whose null is exactly chi2(4) for a consistent filter and it uses the full cross-covariance between position and velocity errors (which the sequential (v) only uses implicitly through the position update). It is not the same number as the sequential sum: by the Gaussian chain rule, 3-D position NIS + sequential (v) equals the 5-D joint (3-D position + velocity) exactly (tested, tests/test_c2_velnis.py), but the 4-D joint drops the vertical position channel, so pos2 + (v) != (pv) in general. (v) alone isolates the velocity channel; (pv) is the 'everything the horizontal GNSS measurement says' statistic.
- Each statistic is reported as run mean and as the maximum of 30-s trailing-window means (same as detector (b) of the earlier analysis).

Fault-free level of the run means (mean / median over the 204 baseline runs, window init; ideal 2 / 2 / 4): nis_mean: 1.27 / 1.17; nisv_mean: 2.73 / 1.75; nispv_mean: 4.00 / 2.97

## Consistency with the earlier implementations

- Position NIS mean vs the earlier full-scale detector run (c2_detectors, same arithmetic): 4080 cells, max |diff| = 0; 30 s-window max: 0. Cells without a counterpart: 0.
- Position NIS mean vs the stored C2 formal results (c2_formal_20261025): 4080 cells, max |diff| = 1.55e-08 (the earlier detector run had 1.55e-08).
- Paired power of pos NIS mean vs tables/power_all.csv of the earlier run: max |diff| over 38 cells = 4.9e-05.

## Thresholds (two-sided half-width, paired units) and in-sample false-alarm

| window | nis_mean | nisv_mean | nispv_mean | nis_w30max | nisv_w30max | nispv_w30max |
|---|---|---|---|---|---|---|
| init | 0.87 (FA 0.051) | 6.71 (FA 0.051) | 6.86 (FA 0.051) | 9.65 (FA 0.051) | 117 (FA 0.051) | 117 (FA 0.051) |
| bias | 0.865 (FA 0.051) | 2.38 (FA 0.051) | 2.71 (FA 0.051) | 9.72 (FA 0.051) | 31.6 (FA 0.051) | 29.9 (FA 0.051) |

## 1. Main table: paired two-sided power [95 % drive-cluster CI], mean-NIS detectors

dNIS_v = mean paired change of the run-mean velocity NIS (fault - baseline), in NIS units (ideal level 2).

| cell | pos NIS (registered) | (v) velocity NIS | (pv) joint 4-D NIS | dNIS_v |
|---|---|---|---|---|
| delay:0.1 | 0 [0.00,0.00] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] | -0.968 |
| delay:0.2 | 0 [0.00,0.00] | 0.03 [0.00,0.06] | 0.03 [0.00,0.06] | -0.636 |
| delay:0.3 | 0 [0.00,0.00] | 0.03 [0.00,0.07] | 0.03 [0.00,0.07] | -0.114 |
| delay:0.5 | 0 [0.00,0.00] | 0.07 [0.00,0.18] | 0.07 [0.00,0.18] | +1.101 |
| gap:0.5 | 0 [0.00,0.00] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] | -0.747 |
| gap:1 | 0 [0.00,0.00] | 0.03 [0.00,0.08] | 0.03 [0.00,0.08] | -0.543 |
| gap:2 | 0 [0.00,0.00] | 0.04 [0.00,0.11] | 0.04 [0.00,0.11] | +1.006 |
| gap:4 | 0 [0.00,0.00] | 0.16 [0.06,0.26] | 0.15 [0.05,0.25] | +5.995 |
| offset:0.5 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | -0.000 |
| offset:1 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | +0.000 |
| offset:2 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | +0.000 |
| offset:4 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | -0.000 |
| offset:8 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | +0.000 |
| offset:16 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | +0.000 |
| biasdrift:3 | 0 [0.00,0.00] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] | -0.514 |
| biasdrift:6 | 0 [0.00,0.00] | 0.04 [0.00,0.11] | 0.04 [0.00,0.11] | +0.214 |
| biasdrift:16 | 0 [0.00,0.00] | 1.00 [1.00,1.00] | 1.00 [1.00,1.00] | +4.909 |
| lever:4 | 0.01 [0.00,0.03] | 0.01 [0.00,0.03] | 0.01 [0.00,0.03] | -0.793 |
| lever:16 | 0.54 [0.32,0.75] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] | -0.770 |
| qscale:0.1 | 0.07 [0.01,0.15] | 1.00 [1.00,1.00] | 1.00 [1.00,1.00] | +20.315 |
| qscale:0.3 | 0 [0.00,0.00] | 0.08 [0.00,0.18] | 0.08 [0.00,0.18] | +4.744 |
| rscale:0.5 | 0.44 [0.39,0.49] | 0.02 [0.00,0.05] | 0.04 [0.00,0.09] | -1.979 |
| rscale:1.5 | 0.95 [0.91,0.98] | 0.07 [0.00,0.17] | 0.07 [0.00,0.17] | +2.227 |
| rscale:2.5 | 1.00 [1.00,1.00] | 0.47 [0.37,0.58] | 0.99 [0.97,1.00] | +11.054 |
| rscale:4 | 1.00 [1.00,1.00] | 1.00 [1.00,1.00] | 1.00 [1.00,1.00] | +27.729 |
| transpose:1 | 0.02 [0.00,0.05] | 0.11 [0.03,0.21] | 0.11 [0.03,0.21] | +16.687 |
| yaw90:1 | 0 [0.00,0.00] | 0.23 [0.09,0.39] | 0.23 [0.09,0.39] | +7.264 |

## 2. Same cells, 30 s window-max statistics

| cell | pos NIS 30 s max | (v) 30 s max | (pv) 30 s max |
|---|---|---|---|
| delay:0.1 | 0 [0.00,0.00] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] |
| delay:0.2 | 0 [0.00,0.00] | 0.05 [0.00,0.11] | 0.05 [0.00,0.11] |
| delay:0.3 | 0 [0.00,0.00] | 0.05 [0.00,0.12] | 0.05 [0.00,0.12] |
| delay:0.5 | 0 [0.00,0.00] | 0.08 [0.00,0.19] | 0.08 [0.00,0.19] |
| gap:0.5 | 0 [0.00,0.00] | 0.01 [0.00,0.03] | 0.01 [0.00,0.03] |
| gap:1 | 0 [0.00,0.00] | 0.03 [0.00,0.07] | 0.03 [0.00,0.07] |
| gap:2 | 0 [0.00,0.00] | 0.06 [0.01,0.13] | 0.06 [0.01,0.13] |
| gap:4 | 0 [0.00,0.00] | 0.12 [0.04,0.21] | 0.12 [0.04,0.21] |
| offset:0.5 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:1 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:2 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:4 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:8 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:16 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| biasdrift:3 | 0 [0.00,0.00] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] |
| biasdrift:6 | 0 [0.00,0.00] | 0.03 [0.00,0.08] | 0.04 [0.00,0.11] |
| biasdrift:16 | 0 [0.00,0.00] | 0.09 [0.02,0.18] | 0.10 [0.02,0.20] |
| lever:4 | 0 [0.00,0.00] | 0.01 [0.00,0.03] | 0.01 [0.00,0.03] |
| lever:16 | 0.76 [0.62,0.89] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] |
| qscale:0.1 | 0.01 [0.00,0.03] | 0.16 [0.05,0.27] | 0.16 [0.05,0.27] |
| qscale:0.3 | 0 [0.00,0.00] | 0.09 [0.02,0.17] | 0.09 [0.02,0.17] |
| rscale:0.5 | 0 [0.00,0.00] | 0.04 [0.00,0.09] | 0.04 [0.00,0.09] |
| rscale:1.5 | 0 [0.00,0.00] | 0.04 [0.00,0.09] | 0.04 [0.00,0.09] |
| rscale:2.5 | 0.28 [0.24,0.33] | 0.14 [0.04,0.25] | 0.14 [0.04,0.25] |
| rscale:4 | 0.64 [0.57,0.72] | 0.40 [0.26,0.54] | 0.43 [0.29,0.57] |
| transpose:1 | 0 [0.00,0.00] | 0.13 [0.04,0.24] | 0.12 [0.03,0.23] |
| yaw90:1 | 0 [0.00,0.00] | 0.16 [0.05,0.29] | 0.17 [0.05,0.30] |

## 3. Registered-but-unreported detectors (taken from report_v2, not recomputed)

From runs/c2_formal_20261025/report_v2.md section 3 (R = cal): 'PAIRED corr two' = the registered NIS-vs-speed correlation detector; 'abs NIS two' = ABSOLUTE position-NIS threshold (quantiles of fault-free runs, not seed-pair differences). Both use the position innovation only. No velocity version of either was computed here.

| cell | PAIRED corr two | abs NIS two (position) |
|---|---|---|
| delay:0.1 | 0 | 0.04 |
| delay:0.2 | 0 | 0.04 |
| delay:0.3 | 0 | 0.03 |
| delay:0.5 | 0 | 0.03 |
| gap:0.5 | 0 | 0.04 |
| gap:1 | 0 | 0.04 |
| gap:2 | 0 | 0.03 |
| gap:4 | 0 | 0.04 |
| offset:0.5 | 0 | 0.04 |
| offset:1 | 0 | 0.04 |
| offset:2 | 0 | 0.04 |
| offset:4 | 0 | 0.04 |
| offset:8 | 0 | 0.04 |
| offset:16 | 0 | 0.04 |
| biasdrift:3 | 0 | 0.03 |
| biasdrift:6 | 0 | 0.03 |
| biasdrift:16 | 0 | 0.04 |
| lever:4 | 0.08 | 0.25 |
| lever:16 | 0.17 | 0.75 |
| qscale:0.1 | 0.06 | 0.26 |
| qscale:0.3 | 0 | 0.04 |
| rscale:0.5 | 0 | 1.00 |
| rscale:1.5 | 0 | 0.88 |
| rscale:2.5 | 0 | 1.00 |
| rscale:4 | 0 | 1.00 |
| transpose:1 | 0 | 0.08 |
| yaw90:1 | 0 | 0.08 |

## 4. All cells (paired two-sided power; CIs and one-sided values in tables/power_all.csv)

| cell | nis_mean | nisv_mean | nispv_mean | nis_w30max | nisv_w30max | nispv_w30max |
|---|---|---|---|---|---|---|
| delay:0.1 | 0 | 0.02 | 0.02 | 0 | 0.02 | 0.02 |
| delay:0.2 | 0 | 0.03 | 0.03 | 0 | 0.05 | 0.05 |
| delay:0.3 | 0 | 0.03 | 0.03 | 0 | 0.05 | 0.05 |
| delay:0.5 | 0 | 0.07 | 0.07 | 0 | 0.08 | 0.08 |
| lever:0.5 | 0 | 0.01 | 0.01 | 0 | 0.01 | 0.01 |
| lever:1 | 0 | 0.01 | 0.01 | 0 | 0.01 | 0.01 |
| lever:2 | 0 | 0.01 | 0.01 | 0 | 0.01 | 0.01 |
| lever:4 | 0.01 | 0.01 | 0.01 | 0 | 0.01 | 0.01 |
| lever:8 | 0.43 | 0.01 | 0.01 | 0.49 | 0.02 | 0.02 |
| lever:16 | 0.54 | 0.02 | 0.02 | 0.76 | 0.02 | 0.02 |
| offset:0.5 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:1 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:2 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:4 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:8 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:16 | 0 | 0 | 0 | 0 | 0 | 0 |
| colorR:5 | 0.35 | 0.03 | 0.04 | 0.05 | 0.04 | 0.04 |
| colorR:15 | 0.31 | 0.02 | 0.02 | 0.08 | 0.02 | 0.02 |
| colorR:45 | 0.13 | 0.02 | 0.02 | 0.08 | 0.02 | 0.02 |
| colorR:120 | 0.12 | 0.02 | 0.02 | 0.06 | 0.02 | 0.02 |
| qscale:0.1 | 0.07 | 1.00 | 1.00 | 0.01 | 0.16 | 0.16 |
| qscale:0.3 | 0 | 0.08 | 0.08 | 0 | 0.09 | 0.09 |
| qscale:3 | 0 | 0.02 | 0.02 | 0 | 0.03 | 0.03 |
| qscale:10 | 0 | 0.02 | 0.02 | 0 | 0.04 | 0.04 |
| rscale:0.5 | 0.44 | 0.02 | 0.04 | 0 | 0.04 | 0.04 |
| rscale:1.5 | 0.95 | 0.07 | 0.07 | 0 | 0.04 | 0.04 |
| rscale:2.5 | 1.00 | 0.47 | 0.99 | 0.28 | 0.14 | 0.14 |
| rscale:4 | 1.00 | 1.00 | 1.00 | 0.64 | 0.40 | 0.43 |
| biasdrift:1 | 0 | 0.01 | 0.01 | 0 | 0.01 | 0.01 |
| biasdrift:3 | 0 | 0.02 | 0.02 | 0 | 0.02 | 0.02 |
| biasdrift:6 | 0 | 0.04 | 0.04 | 0 | 0.03 | 0.04 |
| biasdrift:16 | 0 | 1.00 | 1.00 | 0 | 0.09 | 0.10 |
| gap:0.5 | 0 | 0.02 | 0.02 | 0 | 0.01 | 0.01 |
| gap:1 | 0 | 0.03 | 0.03 | 0 | 0.03 | 0.03 |
| gap:2 | 0 | 0.04 | 0.04 | 0 | 0.06 | 0.06 |
| gap:4 | 0 | 0.16 | 0.15 | 0 | 0.12 | 0.12 |
| transpose:1 | 0.02 | 0.11 | 0.11 | 0 | 0.13 | 0.12 |
| yaw90:1 | 0 | 0.23 | 0.23 | 0 | 0.16 | 0.17 |

## Compute

Local CPU only; 204 world-jobs, 4 workers, wall 5453 s (about 91 min), no forks; estimate before launch 77-90 min (same cell count as the detector run, which took 4600 s, plus the extra per-update solves).


## Reading

Question: is 'NIS cannot see offset / delay / gap / slow bias' only an artefact of using the 2-D position innovation?

- No for delay, offset, slow bias; weak for gap 4 s only. Adding the velocity innovation, sequential (v) or joint (pv), does not make delay (0.1-0.5 s: at most 0.07), gap (0.5-2 s: at most 0.04; gap 4 s: 0.16 [0.06,0.26]), offset (exactly 0 at every level) or biasdrift k = 3 / 6 (0.02 / 0.04) detectable at the same pooled seed-pair two-sided threshold. The 30 s window-max versions do no better (delay <= 0.08, gap <= 0.12, biasdrift:6 <= 0.04). biasdrift:16 is seen by the run-mean (v) at 1.00, but the position NIS (0) and the 30 s max ((v) 0.09) do not see it, and the bias-estimate-change detector of the earlier analysis already saw it at 1.00.
- offset: all three statistics change by exactly 0 (paired difference 0.000 in every run). (inference) A constant ENU offset of all GNSS positions is absorbed in the filter state at initialisation (nothing in the filter depends on absolute position), so no innovation of any kind, position or velocity, can see it; this is structural, not a power problem.
- Where velocity helps: qscale:0.1 (1.00, but the bias+P chi2 of the earlier analysis already gave 1.00), rscale:2.5 / 4 for the 4-D joint (0.99 / 1.00 vs position NIS 1.00, so no gain), transpose 0.11 and yaw90 0.23 (position NIS 0.02 / 0), still weak. Where velocity is worse: lever:16 (position NIS 0.54 and 0.76 window-max vs (v) 0.02), rscale:0.5 / 1.5 (position 0.44 / 0.95 vs (v) 0.02 / 0.07). Velocity NIS is not a replacement of position NIS but a different channel.
- Why power is low: the fault-free run-mean (v) is heavy-tailed across runs (mean 2.73, median 1.75 over the 204 baselines, ideal 2) so the seed-pair threshold is wide (half-width 6.71 NIS units against a delay:0.5 mean shift of +1.1 and gap:4 shift of +6.0). (inference) The velocity channel carries signal for gap 4 s and delay 0.5 s (paired mean up by 6.0 and 1.1; one-sided up power 0.99 for gap:4 and 0.60 for delay:0.5 in tables/power_all.csv) but the fault-free seed-to-seed variance of the statistic is large. One-sided values are secondary and are not a finding.
- The conclusion in the paper that 'NIS (position) does not see delay / gap / offset / slow bias' therefore survives the extension to the velocity innovation at the same threshold convention, with one qualification: velocity NIS gives a weak and imprecise signal for gap 4 s (0.16) and delay 0.5 s (0.07).

Limitations: post hoc; thresholds are pooled seed-pair (conservative, power is a lower bound); the (v) null is not chi2(2) in these worlds (run-mean 2.73, heavy right tail; the synthetic velocity noise is the world's own colored noise model with the cal R), so no chi2 absolute threshold was used and the absolute-threshold analogue for velocity was not computed; the position-NIS absolute-threshold and NIS-speed correlation columns are quoted from report_v2 (section 3). 6 fault seeds per drive, drive-cluster CIs over 17 drives; the gap/delay one-sided upward values are descriptive only.
