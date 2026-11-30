# R2 post hoc supplementary analyses (prepared for version 14)

> English translation of `POSTHOC_V14_REPORT.md`, which is kept unchanged as the record (it is the output written at the time). Run 1, 2 and 3 (R1, R2, R3) are Experiments 1, 2 and 3 of the article. Where the two differ, the original is authoritative.

Date 2026-11-30. Script `scripts/r2_posthoc_v14.py`; all numbers are in `posthoc_v14.json`. **All of these analyses were done after seeing the Experiment 2 results and after seeing the first post hoc analysis (`results/exp2/posthoc_20261128/`)**, and the article labels them as post hoc analyses. No new simulation was run, and no existing file was changed. Trajectories are numbered T01 to T17, and noise days only by the numbers 1 to 8; the numbers of worlds and of flags per noise day are not in the public version (see the note at the beginning of the script).

Thresholds, windows, resampling unit and seed all follow `scripts/r2_posthoc_excess.py`: the thresholds come from the calibration group (seeds 3009–3024), the check group is seeds 3025–3040, and the twin is the run of a fault world (seeds 3003–3008) without the injected error; the window is the bias window for bias drift and the init window for the others; the resampling is over the 17 trajectories, B = 10,000, and the seed and resampling indices are the frozen analysis's `R.boot_idx(hypothesis number, level number)`, with the thresholds recalibrated in every resample.

## 0. Reproducing the existing numbers

The new script first recomputes with the same functions and compares cell by cell with the existing files; the maximum absolute differences are below, all 0 (at floating-point error level), and only then was the new analysis done.

| Compared against | Item | Cells | Maximum absolute difference |
|---|---|---|---|
| `excess_flags.json` (calibrated R) | Position run average (two-sided): fault flagged share / twin flagged share / excess | 41 levels | 0.0e+00 |
| `excess_flags.json` (calibrated R) | Position run average (two-sided): the three 95% interval endpoints | 41 levels | 0.0e+00 |
| `result_r2.json` (det.a) | Flagged share (power) / check-group false-alarm rate / threshold | 41 levels | 0.0e+00 |
| `excess_flags.json` (calibrated R) | Velocity run average (one-sided upward): fault flagged share / twin flagged share / excess | 41 levels | 0.0e+00 |
| `excess_flags.json` (calibrated R) | Velocity run average (one-sided upward): the three 95% interval endpoints | 41 levels | 0.0e+00 |
| `result_r2.json` (det.du) | Flagged share (power) / check-group false-alarm rate / threshold | 41 levels | 0.0e+00 |
| `result_r2.json` (det.a_up; det_set cons / rstar / rfix) | Flagged share, false-alarm rate, threshold | 32 cells | 0.0e+00 |
| `result_r2.json` (v4) | Check-group false-alarm rate: a is 0.077 (init) / 0.066 (bias), a_up is 0.055 / 0.051, du is 0.059 / 0.055 | 6 items | 0.0e+00 |
| `result_r2.json` (dcov) | Change in coverage (fault minus twin) at 10 s, 30 s | 40 levels × 2 | 2.2e-16 |
| `result_r2.json` (gates.V3) | 30 s coverage of all fault-free worlds | 1 item | 0.0e+00 |

The twin position flagged shares are reproduced as 0.098 (init) and 0.127 (bias), and the velocity flagged shares as 0.029 and 0.020, consistent with the article.

Note: for the one-sided upward check (`a_up`), the check-group false-alarm rates in the frozen results are 0.055 for the init window and 0.051 for the bias window; the frozen results are authoritative. `delay:0.001` (a control cell, not in Table 4) has no usable coverage in the frozen results (the mean is null), and this report likewise leaves it blank.

## A. Why the position flagged share of the twins is higher than that of the check group

The statistic is the position run-average NIS, with two-sided 2.5%/97.5% thresholds (calibration group); the twins are the fault-free versions of the 102 fault worlds (`base`@calibrated R), with 272 in the check group and 272 in the calibration group. The fault-free runs of the three groups are the same kind of cell (the same `base`, an R ratio of 1.0 throughout, all passing the initialization gate).

**A1, A2.** The number of worlds of the three groups on each of the 8 noise days, and the number and share of flagged fault-free runs on each noise day, are not in the public version: together with the public noise-day rule, these per-day numbers would allow the recording dates of the noise pool to be recovered (see the note at the beginning of the script). The per-day data are available from the author on request.

The noise day itself has an effect on the fault-free flagged share (calibration + check group, chi-square statistic of day × flagged or not, permutation test p < 0.0001 (init), = 0.0001 (bias)).

**A3. If the composition were the only difference, the expected twin flagged share**

| Item | init window | bias window |
|---|---|---|
| Actual twin flagged share (average over 17 trajectories) [95% resampling interval] | 0.098 [0.039, 0.157] | 0.127 [0.069, 0.196] |
| Check-group flagged share (average over 17 trajectories) [95% resampling interval] | 0.077 [0.048, 0.107] | 0.066 [0.040, 0.092] |
| Expected: per-noise-day flagged share of the check group, weighted by the noise-day composition of the fault worlds [95%] | 0.075 [0.048, 0.104] | 0.063 [0.040, 0.087] |
| Expected: per-noise-day flagged share of calibration + check group, weighted in the same way [95%] | 0.065 [0.049, 0.081] | 0.058 [0.040, 0.078] |
| Expected: weighted by (trajectory × noise day) cells, calibration + check group (approximate standard error) | 0.068 (±0.011) | 0.059 (±0.010) |
| Change due to composition (weighted expectation − check-group flagged share) | -0.002 | -0.003 |
| Remaining difference beyond composition (actual twin − weighted expectation) | +0.023 | +0.064 |
| Twin − check group (paired by trajectory) [95% resampling interval] | +0.021 [-0.039, +0.088] | +0.061 [+0.000, +0.127] |
| Fisher exact test p: twins against the check group / against calibration + check group (treats worlds as independent, optimistic) | 0.530 / 0.209 | 0.061 / 0.019 |
| Seed block: the 6 twin seeds are flagged n times in total; a check-group block of the same size is flagged m times on average; p (all 8,008 check-group blocks listed / 20,000 random blocks from the 32 seeds) | n = 10, m = 7.9; p = 0.2326 / 0.1244 | n = 13, m = 6.8; p = 0.0007 / 0.0011 |
| Tails of the twin flags (lower tail / upper tail); check group (lower tail / upper tail) | 8 / 2; 11 / 10 | 10 / 3; 8 / 10 |

**A4. Trajectories and seed blocks**

- Every group has the same number of worlds per trajectory: 6 per trajectory for the twins, 16 per trajectory for the calibration group and 16 per trajectory for the check group (each of the 17 trajectories accounts for 1/17), so the trajectory composition does not cause the difference.
- Seed blocks: twins 3003–3008, calibration group 3009–3024, check group 3025–3040. With the bias window, the 6 twin seeds are flagged 3, 2, 3, 3, 0 and 2 times (17 worlds per seed), and the average of the other 32 seeds is 1.00 per seed; with the init window the twin seeds are flagged 1, 1, 3, 3, 1 and 1 times, and the average of the others is 1.09.
- The twin flags are concentrated on one of the noise days (the day number and the per-day numbers are not in the public version). Removing that day, the twin flagged share is 0.057 (init) and 0.080 (bias), and for the calibration + check group 0.065 and 0.063. This "concentration on one day" was looked for after seeing the data and serves only as a lead.

**A5. Other possibilities that were checked and excluded**

- Window definition: the twins and the check group use the same window function, the same thresholds (calibration group), and the same statistic-reading function (reproducing the frozen analysis cell by cell, Section 0).
- World type: the twins are in `formal` worlds and the check group in `baseline` worlds; the fields recorded in the files (the proportion of the device models Pixel4/Mi8, the time offset `t_off`, the `noise` kind, the gate) have the same distribution in the three groups (Mi8 worlds make up 12/102, 32/272, 32/272; the mean number of epochs is 1297, 1297, 1297). Whether there are differences beyond what is recorded cannot be checked here.
- Initialization gate: all three groups pass (102/102, 272/272, 272/272), so there is no difference caused by screening. The R ratio is 1.0 in all three groups.
- Overall distribution of the statistic: the mean and standard deviation of the position run-average NIS are 1.247 (0.317) for the twins and 1.242 (0.309) for the check group (init); two-sample KS test p = 0.85 (init), 0.77 (bias). No difference is visible in the overall distribution; the difference is in a few runs in the lower tail.
- Tails of the flags: the twin flags are mostly in the lower tail (init 8/10, bias 10/13), so the one-sided upward check (Section C) does not show this elevation.

**Conclusion A.** The noise-day composition does not explain it: reweighting by the noise-day composition of the fault worlds, the expected twin flagged share is 0.075 (init) and 0.063 (bias), moving only -0.002 and -0.003 from the check group itself, while the actual values are 0.098 and 0.127; weighting by (trajectory × noise day) cells also reaches only 0.068 and 0.059. The explanation that "the noise-day composition of the two groups differs" therefore does not hold; the noise day itself has an effect, but the distributions of the two groups over the days do not differ enough. The remaining difference is +0.021 for init (interval [-0.039, +0.088], compatible with pure sampling fluctuation) and +0.061 for bias (interval [+0.000, +0.127], Fisher p = 0.019, seed-block test p = 0.0007, harder to explain by sampling fluctuation alone); the difference is concentrated in the twins of one of the noise days and in the lower tail, and the cause has not been found.

## B. Excess flagged share under the other three R settings

Statistic and checks: the position run-average NIS, two-sided 2.5%/97.5%, with thresholds from **that setting's own** calibration group (`base`@that setting); the twin is the `base` of the same world and the same setting. Settings: calibrated R (calibrated), enlarged R (`cons`, R variance multiplied by 4), retuned R (`rstar`, tuned in every run to mean NIS = 2), reduced R (`rfix`, R multiplied by 0.55). Levels: the 7 rows of Table S10 of the supplement (the first 5 rows are what Fig. S2b draws; lever 16 m and R ratio 1/16 are dashes in the reduced R column of Table S10). The intervals use the frozen resampling indices of the same level as for calibrated R (`R.boot_idx(det_a, level number)`); the frozen analysis has no intervals for these three settings, so the intervals are new. The flagged shares first reproduce the `det_set` of `result_r2.json` (Section 0, difference 0).

| R setting | Level | Worlds | Fault flagged share | Twin flagged share | Excess [95% interval] | Check-group false-alarm rate |
|---|---|---|---|---|---|---|
| calibrated | delay 0.5 s | 102 | 0.098 | 0.098 | +0.000 [-0.039, +0.010] | 0.077 |
| calibrated | bias drift k = 16 | 102 | 0.088 | 0.127 | -0.039 [-0.088, +0.020] | 0.066 |
| calibrated | IMU gap 4 s | 102 | 0.078 | 0.098 | -0.020 [-0.059, +0.029] | 0.077 |
| calibrated | Q ratio 0.3 | 102 | 0.137 | 0.098 | +0.039 [-0.029, +0.098] | 0.077 |
| calibrated | Q ratio 0.1 | 102 | 0.275 | 0.098 | +0.176 [+0.020, +0.333] | 0.077 |
| calibrated | lever arm 16 m | 102 | 0.755 | 0.098 | +0.657 [+0.451, +0.824] | 0.077 |
| calibrated | R ratio 1/16 | 102 | 1.000 | 0.098 | +0.902 [+0.814, +0.961] | 0.077 |
| enlarged | delay 0.5 s | 102 | 0.069 | 0.069 | +0.000 [-0.020, +0.029] | 0.066 |
| enlarged | bias drift k = 16 | 102 | 0.078 | 0.059 | +0.020 [-0.039, +0.078] | 0.044 |
| enlarged | IMU gap 4 s | 102 | 0.118 | 0.069 | +0.049 [-0.020, +0.108] | 0.066 |
| enlarged | Q ratio 0.3 | 102 | 0.147 | 0.069 | +0.078 [-0.029, +0.235] | 0.066 |
| enlarged | Q ratio 0.1 | 102 | 0.961 | 0.069 | +0.892 [+0.824, +0.951] | 0.066 |
| enlarged | lever arm 16 m | 102 | 0.843 | 0.069 | +0.775 [+0.598, +0.922] | 0.066 |
| enlarged | R ratio 1/16 | 102 | 1.000 | 0.069 | +0.931 [+0.882, +0.971] | 0.066 |
| retuned | delay 0.5 s | 102 | 0.078 | 0.039 | +0.039 [-0.039, +0.118] | 0.085 |
| retuned | bias drift k = 16 | 102 | 0.029 | 0.020 | +0.010 [-0.029, +0.039] | 0.033 |
| retuned | IMU gap 4 s | 102 | 0.078 | 0.039 | +0.039 [-0.020, +0.088] | 0.085 |
| retuned | Q ratio 0.3 | 102 | 0.118 | 0.039 | +0.078 [+0.010, +0.167] | 0.085 |
| retuned | Q ratio 0.1 | 102 | 0.265 | 0.039 | +0.225 [+0.078, +0.353] | 0.085 |
| retuned | lever arm 16 m | 102 | 0.147 | 0.039 | +0.108 [-0.010, +0.167] | 0.085 |
| retuned | R ratio 1/16 | 102 | 0.216 | 0.039 | +0.176 [+0.020, +0.245] | 0.085 |
| reduced | delay 0.5 s | 102 | 0.059 | 0.069 | -0.010 [-0.039, +0.020] | 0.062 |
| reduced | bias drift k = 16 | 102 | 0.069 | 0.078 | -0.010 [-0.059, +0.020] | 0.059 |
| reduced | IMU gap 4 s | 102 | 0.078 | 0.069 | +0.010 [-0.049, +0.039] | 0.062 |
| reduced | Q ratio 0.3 | 102 | 0.088 | 0.069 | +0.020 [-0.029, +0.069] | 0.062 |
| reduced | Q ratio 0.1 | 102 | 0.157 | 0.069 | +0.088 [-0.029, +0.225] | 0.062 |
| reduced | lever arm 16 m | - | - | - | Not possible: this setting has no cells at this level (the frozen experiment ran only the 7 levels of H2 under reduced R) | - |
| reduced | R ratio 1/16 | - | - | - | Not possible: this setting has no cells at this level (the frozen experiment ran only the 7 levels of H2 under reduced R) | - |

**Conclusion B.** For the three errors (delay 0.5 s, bias drift k = 16, IMU gap 4 s), the excess under the four R settings lies between -0.039 and +0.049, 12 of the 12 intervals contain 0, and the largest upper bound is +0.118 (retuned, delay 0.5 s). So "the flagged share is low under all four settings" also holds when seen through the excess (for Q ratio 0.3 under the retuned setting the excess is +0.078 [+0.010, +0.167], and the interval does not contain 0, but it is not among these three errors). The twin flagged share varies with the setting: 0.098 (calibrated), 0.069 (enlarged), 0.039 (retuned), 0.069 (reduced); none of the three new settings has twins as high as calibrated R. For Q ratio 0.1 the excess under the enlarged and retuned settings is +0.892 and +0.225 (intervals do not contain 0); under the reduced setting Q ratio 0.1 is +0.088 [-0.029, +0.225].

## C. One-sided upward position check (a_up)

The statistic is the same as in A and B, the position run-average NIS, but a run is flagged only when it is above the 95th percentile of the calibration group. Thresholds, flagged shares and false-alarm rates reproduce the `det.a_up` of `result_r2.json` item by item (Section 0). The intervals are new, using `R.boot_idx(det_a, level number)` (the frozen a_up had no intervals). Check-group false-alarm rates: init window 0.055, bias window 0.051 (bias drift uses the bias window).

| Level | Window | Fault flagged share | Twin flagged share | Excess [95% interval] | Check-group false-alarm rate | For comparison: two-sided excess (Table 4) |
|---|---|---|---|---|---|---|
| Delay 0.3 s | init | 0.029 | 0.039 | -0.010 [-0.029, +0.020] | 0.055 | -0.010 [-0.039, +0.010] |
| Delay 0.5 s | init | 0.029 | 0.039 | -0.010 [-0.020, +0.029] | 0.055 | +0.000 [-0.039, +0.010] |
| Bias drift k = 3 | bias | 0.049 | 0.049 | +0.000 [-0.020, +0.010] | 0.051 | -0.010 [-0.029, +0.020] |
| Bias drift k = 6 | bias | 0.049 | 0.049 | +0.000 [+0.000, +0.020] | 0.051 | -0.010 [-0.029, +0.020] |
| Bias drift k = 16 | bias | 0.049 | 0.049 | +0.000 [+0.000, +0.049] | 0.051 | -0.039 [-0.088, +0.020] |
| IMU gap 2 s | init | 0.039 | 0.039 | +0.000 [+0.000, +0.029] | 0.055 | +0.000 [-0.029, +0.029] |
| IMU gap 4 s | init | 0.059 | 0.039 | +0.020 [+0.000, +0.049] | 0.055 | -0.020 [-0.059, +0.029] |
| Q ratio 0.3 | init | 0.088 | 0.039 | +0.049 [+0.000, +0.108] | 0.055 | +0.039 [-0.029, +0.098] |
| Q ratio 0.1 | init | 0.314 | 0.039 | +0.275 [+0.147, +0.402] | 0.055 | +0.176 [+0.020, +0.333] |
| Offset 16 m | init | 0.039 | 0.039 | +0.000 [+0.000, +0.000] | 0.055 | +0.000 [+0.000, +0.000] |
| Lever arm 16 m | init | 0.775 | 0.039 | +0.735 [+0.569, +0.873] | 0.055 | +0.657 [+0.451, +0.824] |
| R ratio 1/2.25 | init | 0.863 | 0.039 | +0.824 [+0.765, +0.912] | 0.055 | +0.745 [+0.618, +0.863] |
| R ratio 1/16 | init | 1.000 | 0.039 | +0.961 [+0.912, +0.990] | 0.055 | +0.902 [+0.814, +0.961] |

**Conclusion C.** At five levels (delay 0.5 s, bias drift k = 6 and 16, IMU gap 2 s and 4 s), the one-sided upward check flags 0.029 to 0.059 of the fault worlds, the same as their twins and the false-alarm rate (excess -0.010 to +0.020, largest upper bound +0.049). The twin flagged share of the one-sided version is 0.039 to 0.049, not as high as the 0.098/0.127 of the two-sided version, so the elevated twin share comes from the lower tail. The flagged shares and the false-alarm rate for bias drift are about the same (around 0.05): bias drift k = 3, 6, 16 are flagged at 0.049, 0.049, 0.049. The excess for Q ratio 0.1, lever arm 16 m and the two R ratios is large (+0.275, +0.735, +0.824, +0.961), in the same direction as the two-sided version.

## D. Why the intervals of the velocity check are so wide

The velocity check: the run average of the velocity NIS, one-sided upward, with a 95th-percentile threshold (calibration group), recalibrated in every resample. The three heavy-tailed trajectories are the three with the highest check-group false-alarm rate (init window: T03 (0.562), T11 (0.312), T17 (0.125); the other 14 have at most 0.000), consistent with the per-trajectory table of `report_r2.md`. "Fixed threshold" = the threshold computed once from the whole calibration group (the point threshold), not recalibrated, with the resampling changing only the 17 trajectories and the resampling indices the same as for the original interval.

**D1. Original interval and fixed-threshold interval**

| Level | Window | Fault / twin / excess (point estimate) | Original interval (recalibrated each time) | Fixed-threshold interval | Point threshold |
|---|---|---|---|---|---|
| Bias drift k = 6 | bias | 0.039 / 0.020 / +0.020 | [+0.000, +0.902] | [+0.000, +0.049] | 2.955 |
| Delay 0.3 s | init | 0.069 / 0.029 / +0.039 | [+0.000, +0.657] | [+0.000, +0.108] | 3.262 |
| Bias drift k = 16 | bias | 1.000 / 0.020 / +0.980 | [+0.824, +1.000] | [+0.941, +1.000] | 2.955 |
| IMU gap 4 s | init | 0.990 / 0.029 / +0.961 | [+0.549, +0.990] | [+0.922, +0.990] | 3.262 |

**D2. Distribution of the excess over the 10,000 resamples**

| Level | 2.5% | 25% | Median | 75% | 97.5% | Share < 0.1 | 0.1 to 0.5 | Share > 0.5 | Histogram (-0.1 to 1.0 in 10 bins, counts) |
|---|---|---|---|---|---|---|---|---|---|
| Bias drift k = 6 | 0.000 | 0.020 | 0.039 | 0.794 | 0.902 | 0.532 | 0.096 | 0.372 | [1724, 3659, 365, 201, 163, 393, 382, 533, 2148, 432] |
| Delay 0.3 s | 0.000 | 0.029 | 0.069 | 0.353 | 0.657 | 0.617 | 0.263 | 0.120 | [1069, 5344, 309, 643, 911, 959, 588, 167, 10, 0] |
| Bias drift k = 16 | 0.824 | 0.951 | 0.971 | 0.980 | 1.000 | 0.000 | 0.017 | 0.983 | [0, 0, 15, 105, 42, 11, 0, 12, 279, 9536] |
| IMU gap 4 s | 0.549 | 0.902 | 0.941 | 0.961 | 0.990 | 0.000 | 0.020 | 0.980 | [0, 0, 10, 90, 89, 99, 171, 187, 1306, 8048] |

**D3. The threshold in each resample, and how often the three heavy-tailed trajectories were drawn** (k = how many of the three were drawn at least once in this resample; 10,000 resamples in all)

| Level | Threshold 2.5% / median / 97.5% | Spearman (excess, threshold) | Spearman (threshold, total number of draws of the three) | k | Resamples | Median threshold | Median excess | Share of excess > 0.5 |
|---|---|---|---|---|---|---|---|---|
| Bias drift k = 6 | 2.00 / 2.85 / 5.94 | -0.79 | +0.74 | 0 | 391 | 2.01 | 0.882 | 1.000 |
|  | | |  | 1 | 2431 | 2.08 | 0.814 | 0.730 |
|  | | |  | 2 | 4676 | 2.74 | 0.088 | 0.332 |
|  | | |  | 3 | 2502 | 3.24 | 0.020 | 0.000 |
| Delay 0.3 s | 2.00 / 3.21 / 5.94 | -0.65 | +0.75 | 0 | 372 | 2.03 | 0.569 | 0.664 |
|  | | |  | 1 | 2539 | 2.27 | 0.353 | 0.270 |
|  | | |  | 2 | 4569 | 3.21 | 0.059 | 0.058 |
|  | | |  | 3 | 2520 | 3.99 | 0.059 | 0.000 |
| Bias drift k = 16 | 2.00 / 2.85 / 5.94 | +0.44 | +0.74 | 0 | 336 | 2.01 | 0.941 | 1.000 |
|  | | |  | 1 | 2560 | 2.08 | 0.961 | 0.996 |
|  | | |  | 2 | 4609 | 2.74 | 0.980 | 0.984 |
|  | | |  | 3 | 2495 | 3.24 | 0.980 | 0.964 |
| IMU gap 4 s | 2.00 / 3.21 / 5.94 | -0.60 | +0.73 | 0 | 352 | 2.03 | 0.941 | 1.000 |
|  | | |  | 1 | 2481 | 2.27 | 0.951 | 0.994 |
|  | | |  | 2 | 4605 | 3.21 | 0.951 | 0.983 |
|  | | |  | 3 | 2562 | 3.98 | 0.912 | 0.958 |

**Conclusion D.** For bias drift k = 6, the width of the interval comes from the threshold being recalibrated in every resample, and the distribution of the excess over the resamples is bimodal (53% below 0.1, 37% above 0.5, with only 10% in between); the threshold is about 2.0 when none of the three heavy-tailed trajectories is drawn and about 3.2 when all three are drawn (point threshold 2.95), and the median excess is 0.88 in the former and 0.02 in the latter; the fixed-threshold interval is [+0.000, +0.049], the original interval [+0.000, +0.902]. Delay 0.3 s goes in the same direction but is not bimodal, being a low peak plus a long tail (62% below 0.1, 12% above 0.5), with a fixed-threshold interval of [+0.000, +0.108] and an original interval of [+0.000, +0.657]. For bias drift k = 16 and IMU gap 4 s the resampling distribution is not bimodal and falls almost entirely above 0.9 (98% and 98% above 0.5), and the relation between the threshold level and the number of draws of the three is much weaker (for different k the median excess is 0.94 to 0.98 and 0.94 to 0.91); the width in these two cases (fixed-threshold [+0.941, +1.000] and [+0.922, +0.990], original interval [+0.824, +1.000] and [+0.549, +0.990]) is caused by the recalibration each time but is not bimodal.

## E. Level values of the coverage

Coverage = the share of cases in which the 95% region drawn from the covariance reported by the filter contains the true value at outage durations of 10 s / 30 s. The averaging is the same as in the article: first average over the seeds within a trajectory, then over the 17 trajectories; the fault worlds and the twins use the same set of worlds (those where both are finite). "Change" = fault − twin, compared level by level with the `dcov` of `result_r2.json`, with a maximum difference of 2.2e-16.

| Level | 10 s fault | 10 s twin | 10 s change | 30 s fault | 30 s twin | 30 s change |
|---|---|---|---|---|---|---|
| Delay 0.3 s | 0.781 | 0.877 | -0.096 | 0.844 | 0.918 | -0.074 |
| Delay 0.5 s | 0.675 | 0.877 | -0.202 | 0.753 | 0.918 | -0.165 |
| Bias drift k = 3 | 0.791 | 0.877 | -0.086 | 0.692 | 0.918 | -0.226 |
| Bias drift k = 6 | 0.570 | 0.877 | -0.308 | 0.339 | 0.918 | -0.579 |
| Bias drift k = 16 | 0.115 | 0.877 | -0.762 | 0.055 | 0.918 | -0.863 |
| IMU gap 2 s | 0.709 | 0.877 | -0.169 | 0.669 | 0.918 | -0.249 |
| IMU gap 4 s | 0.553 | 0.877 | -0.324 | 0.456 | 0.918 | -0.462 |
| Q ratio 0.3 | 0.342 | 0.877 | -0.536 | 0.263 | 0.918 | -0.655 |
| Q ratio 0.1 | 0.084 | 0.877 | -0.793 | 0.045 | 0.918 | -0.873 |
| Offset 16 m | 0.006 | 0.877 | -0.871 | 0.881 | 0.918 | -0.037 |
| Lever arm 16 m | 0.017 | 0.877 | -0.860 | 0.880 | 0.918 | -0.038 |
| R ratio 1/2.25 | 0.721 | 0.877 | -0.156 | 0.828 | 0.918 | -0.090 |
| R ratio 1/16 | 0.239 | 0.877 | -0.638 | 0.480 | 0.918 | -0.438 |

**Which group the 0.913 was computed from** (fault-free worlds, drive-cluster mean = first average within a trajectory, then over the 17 trajectories)

| Group | Worlds | 10 s | 30 s |
|---|---|---|---|
| all fault-free (cal + check + twins) | 646 | 0.878 | 0.913 |
| calibration group | 272 | 0.885 | 0.916 |
| check group | 272 | 0.872 | 0.908 |
| twins | 102 | 0.877 | 0.918 |

**Conclusion E.** The 0.913 at 30 s is computed from all 646 fault-free worlds (calibration group 272 + check group 272 + twins 102), the same number as the V3 gate of `result_r2.json`; the twins alone give 0.918 (0.877 at 10 s). The article's "change" is against the twins, so "from what to what" should take the twins as the starting point: for example bias drift k = 16 falls at 30 s from 0.918 to 0.055 (change -0.863); if 0.913 is written as the starting point, the difference is 0.858, which is inconsistent with the 0.863 in the table. Offset 16 m and lever arm 16 m fall at 10 s to 0.006 and 0.017, and at 30 s hardly change (0.881, 0.880).

## Limitations and what was not done

- Everything is descriptive analysis done after seeing the results; the p values in Section A (Fisher, seed block, per-noise-day tests) are not corrected for multiple comparisons, and "concentrated on one day" is a lead found after seeing the data, not a hypothesis test. The null distribution of the seed-block test comes from 16 or 32 seeds, and its variance may be smaller than the binomial one, so the p value may be too small; Fisher treats worlds as independent and ignores the trajectory clusters, and is likewise optimistic.
- A: the cause of the elevated twins has **not been found**. Only the noise-day composition, the (trajectory × noise day) composition, the window, the thresholds, the R ratio, the initialization gate and the fields recorded in the files were excluded. Not checked: differences outside the world files (for example the execution environment of `formal` and `baseline` worlds), why one of the noise days is especially high for the twins, and the random streams per seed.
- B: the intervals of the three new settings use the frozen resampling indices of the same level as for calibrated R, not the indices of the frozen analysis under these settings (the frozen analysis has no intervals for them); the numbers differ slightly depending on the indices, and the conclusion does not depend on it. Reduced R has no cells for lever arm 16 m and R ratio 1/16 (the frozen experiment did not run them), so these two rows are not possible. The flags under retuned R are of the NIS after R was retuned, and the twin is also after retuning.
- C: the lower ends of the intervals of the one-sided upward check are often pressed to 0 (a one-sided check cannot give a negative excess because an error raises NIS), so the widths cannot be compared cell by cell with the intervals of the two-sided version. Only the 13 levels of Table 4 were done; the other levels in the JSON are two-sided and velocity checks.
- D: the three heavy-tailed trajectories were chosen after seeing the check-group false-alarm rate; "bimodal" is described with two cut points, 0.1 and 0.5, and the cut points are arbitrary. The fixed-threshold interval does **not** include the uncertainty of the threshold itself; it only shows where the interval width comes from, and should not be taken as an interval that can replace the original one. Only 4 levels were done.
- E: `delay:0.001` also has no coverage in the frozen results, so it is not listed; the coverage intervals were not recomputed (the frozen results already have them).
- Not done: the excess of the c1/c3 sequential checks under the other R settings; the excess of the velocity check under the other R settings; resampling intervals with the noise day as the cluster.
