EXPLORATORY / post hoc — not part of C2 §12 preregistration

# C2 supplementary exploratory analyses (2026-10-30)

Seen-after-the-fact analyses answering four likely reviewer questions. No p-values, no change to F1/F2. Source: the per-run results of Experiment 1 (read-only; not released, see docs/experiment1_tables.md) and re-runs (scripts/c2_supp.py, c2_supp_lib.py, c2_supp_analyze.py). Cluster = drive (17), 95% drive-cluster bootstrap CI. Reduced scale is stated per item. Inferences are marked (inference).

## Summary (details and scale below)

1. NIS invisibility of gaps does not depend on the resampler: paired NIS power is 0 for gap 0.5-4 s under binned and integral, on regular (1a) and irregular (1b) IMU; dNIS <= +0.04. The coverage loss also persists with the integral resampler (1b, T=30: gap:4 -0.45 binned vs -0.47 integral; gap:2 -0.18 vs -0.20). With the 200 Hz regular IMU (1a) the integral resampler gives a larger loss (gap:4 -0.57 vs -0.44), which 1b shows to be an end-sample-noise effect of 200 Hz data, not a binning artefact.
2. Other detectors see more than NIS only where the fault changes the innovations or the bias estimate strongly: the 30-s window max beats NIS mean on lever (0.69 vs 0.55 at 16 m), bias-estimate drift detects biasdrift:16 (1.00) but not k=3/6 (0.02/0.04); offset, delay, gap, qscale:0.3 stay undetectable by every detector. Innovation lag-1 autocorrelation helps little.
3. Within-donor thresholds are 2-3x tighter (half-width 0.26-0.60 vs pooled 0.87) and raise power for the detectable cells (lever:4 0.01 -> 0.45, lever:16 0.54 -> 0.90, colorR, rscale:0.5); the biasdrift / gap / offset / delay / yaw90 cells stay at 0.
4. Irregular stamps with ARW-level gyro noise: binned vs integral differ by only +0.007 coverage at T=30 and 0 in NIS; the bin artefact is visible in the gyro angle error (about 5x larger) but ~20x smaller than the 0.021 rad of the real Uncal data. The C3 magnitude is NOT reproduced by this synthetic IMU (direction only).

Compute: local CPU only, 4 workers; about 120 core-minutes of filter runs in total (wall ~1 h); no Kaggle.

## 0. Reproduction check (re-run pipeline vs stored formal results)

Baseline cal, binned, regular IMU, 34 worlds (drive x seed 1000/1001): max |NIS mean difference| = 1.08e-11; max |coverage difference| (T=10/30/60) = 0.00e+00. The wrappers (`prepare_ex`, `run_filter_ex`) reproduce `c2.prepare` / `c2.run_filter` numerically.

## 1. gap cells with integral-preserving resampling (resamp.resample_integral, gyro) instead of ekf.resample bins

Scale: 17 drives x seeds (1000, 1001, 1002) = 51 worlds (formal had 6 seeds; the binned side below is restricted to the same worlds, taken from the stored formal results). Switch: `c2_supp_lib.prepare_ex(resampler='integral')`; ekf.resample / inject.py untouched. Caution: the synthetic IMU here is regular 200 Hz white-noise samples; the integral resampler bridges a gap from the two raw END samples, so the integral column also carries an end-sample-noise effect that a real 50 Hz sensor would not have. Read 1b (irregular, real-rate IMU, both resamplers re-run) for the resampler question.

Delta = coverage(gap) - coverage(same-world baseline under the same resampler); drive-mean [95% CI]. Power = paired NIS two-sided detection power at the formal pooled seed-pair thresholds (5% FA), drive mean.

| cell | resampler | dCov T=10 | dCov T=30 | dCov T=60 | dNIS | paired NIS power |
|---|---|---|---|---|---|---|
| gap:0.5 | binned (formal, same worlds) | -0.016 [-0.035, +0.006] | -0.014 [-0.034, +0.007] | -0.027 [-0.049, -0.008] | -0.004 | 0 (not detectable at this threshold) |
| gap:0.5 | integral | -0.045 [-0.075, -0.020] | -0.055 [-0.092, -0.024] | -0.064 [-0.092, -0.039] | -0.002 | 0 (not detectable at this threshold) |
| gap:1 | binned (formal, same worlds) | -0.055 [-0.075, -0.031] | -0.089 [-0.115, -0.064] | -0.106 [-0.119, -0.094] | -0.004 | 0 (not detectable at this threshold) |
| gap:1 | integral | -0.103 [-0.122, -0.084] | -0.168 [-0.198, -0.139] | -0.242 [-0.268, -0.216] | -0.002 | 0 (not detectable at this threshold) |
| gap:2 | binned (formal, same worlds) | -0.152 [-0.186, -0.118] | -0.247 [-0.282, -0.213] | -0.332 [-0.358, -0.306] | -0.001 | 0 (not detectable at this threshold) |
| gap:2 | integral | -0.194 [-0.239, -0.149] | -0.370 [-0.418, -0.326] | -0.448 [-0.482, -0.414] | +0.007 | 0 (not detectable at this threshold) |
| gap:4 | binned (formal, same worlds) | -0.297 [-0.336, -0.257] | -0.440 [-0.468, -0.413] | -0.529 [-0.553, -0.502] | +0.018 | 0 (not detectable at this threshold) |
| gap:4 | integral | -0.388 [-0.419, -0.351] | -0.574 [-0.613, -0.533] | -0.673 [-0.702, -0.643] | +0.037 | 0 (not detectable at this threshold) |

Baseline (no fault) absolute coverage, same worlds:

| resampler | T=10 | T=30 | T=60 | NIS mean |
|---|---|---|---|---|
| binned (formal) | 0.881 | 0.933 | 0.941 | 1.30 |
| integral | 0.881 | 0.929 | 0.937 | 1.30 |

Resampler effect on the gap loss (dCov T=30 integral minus binned, same drives; negative = integral loses more):

- gap:0.5: -0.041 [-0.062, -0.023]
- gap:1: -0.079 [-0.103, -0.053]
- gap:2: -0.123 [-0.165, -0.084]
- gap:4: -0.134 [-0.170, -0.096]

gap:4, dCov T=30 by time since the last gap (dgap, s), paired by fork time; pooled forks over drives/seeds:

| dgap bin (s) | binned n | binned dCov30 | integral n | integral dCov30 |
|---|---|---|---|---|
| 0-5 | 115 | -0.843 | 126 | -0.825 |
| 5-15 | 136 | -0.507 | 144 | -0.611 |
| 15-30 | 134 | -0.425 | 142 | -0.592 |
| 30-60 | 141 | -0.348 | 153 | -0.601 |
| 60-inf | 225 | -0.249 | 235 | -0.387 |

### 1b. Same, on the irregular-stamp synthetic IMU (gyro 19/20 ms, accel 16/17 ms): binned vs integral, both re-run

Scale: 17 drives x seeds [1000, 1001, 1002]. Reason for 1b: in 1a the regular synthetic IMU is 200 Hz white-noise samples; the integral resampler bridges a gap with the mean rate between the two raw END samples (single 200 Hz samples, noise sd 0.021 rad/s), the binned one with the 4-sample bin averages (0.011 rad/s). A real 50 Hz sensor has no such averaging advantage, so 1a mixes a resampler effect with a sample-noise effect; 1b gives both resamplers an IMU of real rate.

| cell | resampler | dCov T=10 | dCov T=30 | dCov T=60 | dNIS | paired NIS power |
|---|---|---|---|---|---|---|
| gap:0.5 | bin | -0.010 [-0.026, +0.003] | -0.017 [-0.034, -0.004] | -0.013 [-0.034, +0.003] | +0.000 | 0 (not detectable at this threshold) |
| gap:0.5 | integral | -0.006 [-0.018, +0.006] | -0.019 [-0.035, -0.006] | -0.019 [-0.041, -0.001] | +0.000 | 0 (not detectable at this threshold) |
| gap:1 | bin | -0.026 [-0.039, -0.013] | -0.040 [-0.058, -0.024] | -0.061 [-0.082, -0.040] | -0.001 | 0 (not detectable at this threshold) |
| gap:1 | integral | -0.027 [-0.042, -0.012] | -0.039 [-0.060, -0.020] | -0.060 [-0.076, -0.044] | -0.001 | 0 (not detectable at this threshold) |
| gap:2 | bin | -0.114 [-0.145, -0.085] | -0.184 [-0.215, -0.150] | -0.193 [-0.222, -0.165] | +0.003 | 0 (not detectable at this threshold) |
| gap:2 | integral | -0.126 [-0.163, -0.091] | -0.203 [-0.239, -0.167] | -0.224 [-0.270, -0.187] | +0.004 | 0 (not detectable at this threshold) |
| gap:4 | bin | -0.333 [-0.419, -0.262] | -0.452 [-0.537, -0.382] | -0.489 [-0.559, -0.426] | +0.042 | 0 (not detectable at this threshold) |
| gap:4 | integral | -0.323 [-0.406, -0.258] | -0.471 [-0.560, -0.398] | -0.506 [-0.577, -0.446] | +0.037 | 0 (not detectable at this threshold) |

Resampler effect on the gap loss, irregular IMU (dCov T=30 integral minus binned, drive-paired; negative = integral loses more):

- gap:0.5: -0.002 [-0.008, +0.005]
- gap:1: +0.001 [-0.014, +0.014]
- gap:2: -0.020 [-0.039, -0.005]
- gap:4: -0.019 [-0.034, -0.004]

## 2. Other detectors (paired, seed-pair thresholds at 5% FA, as in §12.4)

What the stored C2 outputs contain: per cell only whole-run NIS mean / median, along-track mean, corr(NIS, speed) and the per-fork outage records -- **no innovation series, no bias-state or P history**. So windowed NIS, bias-state tests and innovation autocorrelation = **需重跑** (missing: per-update NIS / innovation / bias estimate / P_b). They were re-run here with `run_filter_ex`, which records those series (same arithmetic as c2.run_filter, item 0).

Scale: baseline seeds [1000, 1001, 1002, 1006, 1007, 1008, 1009, 1010, 1011] (9 per drive -> 72 ordered seed pairs per drive for thresholds); fault cells on seeds [1000, 1001, 1002], 13 cells (lever 8/16, offset 16, biasdrift 3/6/16, gap 4, rscale 4, colorR 5, qscale 0.3, delay 0.5, yaw90, transpose), R=cal, gate on. Binned resampler, regular synthetic IMU (as C2). Thresholds are recomputed on this re-run's own baselines (also for NIS, so the NIS column is comparable and differs slightly from the formal 12-seed numbers).

Thresholds (two-sided half-widths hi; paired Delta units):

| window | nis_mean | w30max | bias_chi2 | bias_drift | ac1 |
|---|---|---|---|---|---|
| init | 0.864 | 10.2 | 1.42e+03 | 55.1 | 0.235 |
| bias | 0.865 | 10.2 | 1.43e+03 | 34.1 | 0.232 |

Paired detection power (drive mean over seeds), two-sided unless noted; entries 0 = undetectable at this threshold, not 'no effect'. w30max is also shown one-sided up.

| cell | win | NIS mean (ref) | 30-s window max of mean NIS | bias states + P: mean b'P_b^-1 b | bias-estimate 60-s change / (q*sqrt60) | lag-1 autocorr of standardised innovation | w30max (up) |
|---|---|---|---|---|---|---|---|
| biasdrift:3 | bias | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.02 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| biasdrift:6 | bias | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.04 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| biasdrift:16 | bias | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.51 | 1.00 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| colorR:5 | init | 0.31 | 0.02 | 0 (not detectable at this threshold) | 0.02 | 0.16 | 0.02 |
| delay:0.5 | init | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.04 | 0.08 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| gap:4 | init | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.04 | 0.06 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| lever:8 | init | 0.43 | 0.45 | 0 (not detectable at this threshold) | 0.02 | 0.24 | 0.55 |
| lever:16 | init | 0.55 | 0.69 | 0 (not detectable at this threshold) | 0.02 | 0.45 | 0.73 |
| offset:16 | init | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| qscale:0.3 | init | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.02 | 0.04 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| rscale:4 | init | 1.00 | 0.47 | 0.10 | 0.14 | 0 (not detectable at this threshold) | 0.78 |
| transpose:1 | init | 0.02 | 0 (not detectable at this threshold) | 0.18 | 0.14 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |
| yaw90:1 | init | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.18 | 0.16 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) |

Mean paired Delta (fault - same-world baseline) of each statistic, drive mean:

| cell | nis_mean | w30max | bias_chi2 | bias_drift | ac1 |
|---|---|---|---|---|---|
| biasdrift:3 | -0.00262 | -0.0216 | +37.9 | -2.25 | -0.000144 |
| biasdrift:6 | +0.000168 | -0.0293 | +181 | +5.39 | +0.00084 |
| biasdrift:16 | +0.0267 | -0.0218 | +1.63e+03 | +74 | +0.0112 |
| colorR:5 | +1.34 | +0.749 | -12.6 | -5.89 | +0.124 |
| delay:0.5 | +0.000165 | -0.0113 | +165 | -0.922 | +4.73e-05 |
| gap:4 | +0.0179 | +0.00241 | +326 | +17 | +0.00503 |
| lever:8 | +0.764 | +7.35 | -15.1 | -7.37 | +0.157 |
| lever:16 | +1.66 | +10.5 | +1.06 | -4.66 | +0.221 |
| offset:16 | -6.83e-14 | -2.26e-12 | +1.16e-09 | +6.97e-10 | -1.38e-14 |
| qscale:0.3 | +0.0102 | +0.0793 | +912 | -5.38 | +0.00511 |
| rscale:4 | +6.13 | +10.1 | +4.09e+03 | +24.4 | -0.11 |
| transpose:1 | +0.0842 | +0.29 | +7.38e+05 | +582 | +0.0152 |
| yaw90:1 | +0.0156 | -0.00494 | +2.32e+03 | +32.2 | +0.00339 |

Baseline level of each statistic (drive-mean of fault-free runs): nis_mean = 1.28; w30max = 4.69; bias_chi2 = 193; bias_drift = 8.75; ac1 = 0.458

## 3. Thresholds within donor date instead of pooled over donors

Full formal scale (no re-run): 204 fault-free cal runs (17 drives x 12 seeds), 8 donor dates. In a formal world the fault cell and its baseline share the donor, so the true paired null does not contain donor-to-donor spread, but the pooled seed-pair thresholds (§12.4) difference runs that have DIFFERENT donors (donor = date[(crc32(drive)+seed) mod n], so within a drive two seeds share a donor only when they differ by a multiple of n). Definition used here (a choice; an inference of what 'within donor' should mean): centre each run's NIS mean on its drive mean, then for each donor take all ordered pairs of different runs with that donor (across drives) -> that donor's 5% thresholds; a fault cell is judged against the thresholds of its own donor. Control 'pooled-centred' = same centring, all pairs regardless of donor (separates the effect of centring from the effect of donor splitting). Caveat (inference): runs of the same donor resample the same few residual series, so their noise is more alike than across donors; within-donor spread is therefore smaller by construction, and the true same-world null is exactly 0, so both pooled and within-donor thresholds are conservative -- the within-donor ones less so.

Threshold half-width hi (two-sided 2.5% tail) of the paired NIS statistic, window init:

- registered pooled (within-drive seed pairs): 0.870 (sd 0.463)
- pooled-centred control: 0.847 (sd 0.444)
- within donor: 0.255 to 0.596 over the 8 noise days (values by noise day are not given, because with the released code they would help identify the recording days of the noise pool)

Within-donor pair sd: median 0.183, range 0.135-0.306 (pooled 0.463).

Paired NIS two-sided detection power (drive mean over 6 seeds), registered pooled threshold vs pooled-centred control vs own-donor threshold:

| cell | pooled (registered) | pooled-centred | within donor | change (donor - pooled) |
|---|---|---|---|---|
| biasdrift:1 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| biasdrift:3 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| biasdrift:6 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| biasdrift:16 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| colorR:5 | 0.35 | 0.35 | 0.56 | +0.206 |
| colorR:15 | 0.31 | 0.31 | 0.38 | +0.069 |
| colorR:45 | 0.13 | 0.15 | 0.34 | +0.216 |
| colorR:120 | 0.12 | 0.12 | 0.45 | +0.333 |
| delay:0.1 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| delay:0.2 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| delay:0.3 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| delay:0.5 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| gap:0.5 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| gap:1 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| gap:2 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| gap:4 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| lever:0.5 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| lever:1 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| lever:2 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| lever:4 | 0.01 | 0.01 | 0.45 | +0.441 |
| lever:8 | 0.43 | 0.45 | 0.70 | +0.265 |
| lever:16 | 0.54 | 0.57 | 0.90 | +0.363 |
| offset:0.5 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| offset:1 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| offset:2 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| offset:4 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| offset:8 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| offset:16 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| qscale:0.1 | 0.07 | 0.07 | 0.16 | +0.088 |
| qscale:0.3 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0.01 | +0.010 |
| qscale:3 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| qscale:10 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |
| rscale:0.5 | 0.44 | 0.51 | 0.99 | +0.549 |
| rscale:1.5 | 0.95 | 1.00 | 1.00 | +0.049 |
| rscale:2.5 | 1.00 | 1.00 | 1.00 | +0.000 |
| rscale:4 | 1.00 | 1.00 | 1.00 | +0.000 |
| transpose:1 | 0.02 | 0.02 | 0.07 | +0.049 |
| yaw90:1 | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | 0 (not detectable at this threshold) | +0.000 |

Summary: 38 cells; change in power (donor - pooled): median +0.000, max +0.549 (rscale:0.5), min +0.000; cells with change > +0.05: 9. Cells with pooled power exactly 0: 25; of those still 0 within donor: 24.

## 4. Synthetic IMU with irregular stamps: binned vs integral resampling, fault-free baseline

Scale: 17 drives x seeds [1000, 1001, 1002]; same worlds as the formal regular-IMU baseline (same truth, noise, 200 Hz signal), only the sampling differs. Irregular stamps (`irregular_stamps`, `irregularize`): gyro dt in {19, 20} ms i.i.d. with P(19)=0.725 (mean rate 51.9 Hz; empty 50-Hz bins 0.002, 2+ sample bins 0.039; real Pixel4 2022 Uncal per imu_rate table: 51.9 Hz, 0.006 / 0.043), accel dt in {16, 17} ms (61.2 Hz). Each stamped sample is the mean rate over the cell between neighbouring stamp midpoints, so the raw samples integrate to the true angle exactly. Fault-free, R=cal, gate on, forks every 60 s.

| IMU / resampler | cov T=10 | cov T=30 | cov T=60 | NIS mean | 2D-NEES>bound share T=30 |
|---|---|---|---|---|---|
| regular 200 Hz IMU, binned (formal, same worlds) | 0.881 [0.847,0.912] | 0.933 [0.900,0.961] | 0.941 [0.914,0.962] | 1.30 | 0.067 |
| irregular, binned (ekf.resample) | 0.884 [0.861,0.905] | 0.936 [0.917,0.955] | 0.938 [0.920,0.955] | 1.30 | 0.064 |
| irregular, integral (resample_integral) | 0.885 [0.859,0.910] | 0.943 [0.922,0.962] | 0.947 [0.931,0.964] | 1.30 | 0.057 |

Paired differences of drive means (same drives):

- cov T=10: irregular, binned (ekf.resample) minus regular 200 Hz IMU, binned (formal, same worlds): +0.003 [-0.013, +0.025]
- cov T=30: irregular, binned (ekf.resample) minus regular 200 Hz IMU, binned (formal, same worlds): +0.003 [-0.010, +0.023]
- NIS mean: irregular, binned (ekf.resample) minus regular 200 Hz IMU, binned (formal, same worlds): -0.005 [-0.015, +0.001]
- cov T=10: irregular, integral (resample_integral) minus regular 200 Hz IMU, binned (formal, same worlds): +0.004 [-0.011, +0.026]
- cov T=30: irregular, integral (resample_integral) minus regular 200 Hz IMU, binned (formal, same worlds): +0.010 [-0.001, +0.029]
- NIS mean: irregular, integral (resample_integral) minus regular 200 Hz IMU, binned (formal, same worlds): -0.005 [-0.015, +0.001]
- cov T=10: irregular, integral (resample_integral) minus irregular, binned (ekf.resample): +0.001 [-0.007, +0.010]
- cov T=30: irregular, integral (resample_integral) minus irregular, binned (ekf.resample): +0.007 [+0.001, +0.013]
- NIS mean: irregular, integral (resample_integral) minus irregular, binned (ekf.resample): +0.000 [-0.000, +0.000]


Direct check, gyro angle error over 30 s windows (RMS over axes/windows, rad; seed 1000, 17 drives, vs fine-signal angle): binned 9.72e-04 (range 9.5e-04-1.0e-03), integral 1.78e-04. C3 diagnosis on the REAL Uncal gyro (separate angle check, not in this repository): ~0.021 rad per 30 s, against the filter's assumed 0.014 rad. (inference) The synthetic gyro noise is white at exactly the filter's qg, so mis-weighting of double/empty bins adds little here; the real-data artefact is therefore larger than what stamp irregularity alone produces with ARW-level noise (the real gyro has more high-frequency content than the filter's white model).
