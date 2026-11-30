# Run 2 post hoc descriptive analysis: bank of cumulative innovation monitors and excess flagged share

> English translation of `POSTHOC_REPORT.md`, which is kept unchanged as the record (it is the output written at the time). Run 1, 2 and 3 (R1, R2, R3) are Experiments 1, 2 and 3 of the article. Where the two differ, the original is authoritative.

Date: 2026-11-28. **Both analyses were written after the Run 2 results were known, so they are not part of the frozen R2 design** (`research/phase3/stage6/R2_DESIGN.md`). No existing file was modified, no simulation was run, and nothing was committed. Everything is descriptive, with no hypothesis tests; in the article they are labeled post hoc.

Files (`results/exp2/posthoc_20261128/`): `bank_spec.txt` (the choices fixed before any fault run was read, with a timestamp), `bank_flags.txt/.json`, `excess_flags.txt/.json`, `excess_verification.txt`, `bank_run_log.txt`, `excess_run_log.txt`; scripts `scripts/r2_posthoc_bank.py`, `scripts/r2_posthoc_excess.py`. The tables contain only summary values per level, with no rows per world, per trajectory, or per date.

## 1. What was done

**Analysis 1 (bank of monitors).** Following Quartararo and Langel (2022), Sections 3.2 to 3.4: a snapshot monitor (Eq. 4, NIS against a χ² threshold) plus N finite-window cumulative monitors (Eq. 5, the sum of the NIS of the most recent k updates, with m×k degrees of freedom); an alarm is raised when any monitor exceeds its threshold (Eq. 8); the false-alarm rate of the whole bank is split equally by the Boole inequality of Eqs. 6 and 7, Pfa_i = Pfa_req/(N+1). One bank is built for position NIS and one for velocity NIS (the velocity bank serves as a comparison).
**Analysis 2 (excess flagged share of the existing detectors).** For the detectors already in the frozen analysis (a: unpaired position NIS run average, two-sided 2.5/97.5%; c1: position NIS CUSUM, κ=0.02σ0; c3: position NIS window maximum, N=60, with 30 and 300 added; du: unpaired velocity NIS, one-sided 95%), with the same thresholds and windows as the frozen analysis, compute "flagged share of fault runs − flagged share of the fault-free twins of the same world".

Definitions common to both: twin = the base@cal run of the same (drive, seed) world, using the same window (the bias window for bias drift, the init window for everything else including biasdrift_late, as in the frozen analysis); the flagged share follows the frozen analysis's calculation of "power" (take the proportion within each trajectory first, then average over the 17 trajectories); rule A3 (a world enters the analysis only if its same-world base passes initialization); the intervals come from a resampling with trajectories as clusters (17 trajectories, B=10,000, random seed 20261127 via the frozen `boot_idx`, percentile 95% interval, thresholds recalibrated in every resample).

## 2. Choices fixed before the fault runs were read, and the evidence for it

- These choices were written down and saved after the Run 2 results were known, before the script first read any fault world (the whole analysis is post hoc; the evidence is only file-level timestamps and hashes, with no git commit and no external timestamp, so this is not a registered pre-registration). The choices are written in the script header, and at **2026-11-28T20:16:05+08:00** they were saved as `bank_spec.txt` with `--spec-only` (it contains the sha256 of its body, `1ad0b161…f020`). When the script runs, it refuses to continue if the body of that file differs from the script constants.
- Order of file reading inside the script: first the calibration group (seeds 3009–3024) and the check group (3025–3040), two batches of worlds that contain "only fault-free baselines", from which all thresholds and false-alarm rates are computed; **the fault worlds are opened last** (seeds 3003–3008). The line at 20:17:07 in `bank_run_log.txt` records the time of the first read of a fault world and the spec sha256 at that time (the same as the one written at 20:16:05).
- Content fixed (columns in the table below): window set K = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512} accepted updates (about seconds; snapshot + N=9 cumulative monitors, 10 monitors in total; the Quartararo and Langel paper gives only a linear-step example with N=60, B=10, so a geometric series is used, up to the first power of 2 that covers 300 s); three kinds of threshold (T1 theoretical, applied per epoch at the nominal level: Pfa_i = nominal/10; T2 theoretical, with a further Bonferroni correction over N_REF=1000 epochs; T3 empirical: one common quantile q for all monitors, applied to the per-run maxima of the calibration group, with the smallest q found by bisection such that the share of calibration runs in which any monitor alarms is ≤ nominal, separately per window and per statistic); nominal 0.05 and 0.10; flagged = any monitor exceeds its threshold at any time within the statistics window; updates skipped by the gate and force-accepted updates do not enter the sequence (as in the frozen analysis), with 2 degrees of freedom per update.
- What had been done before the choices were fixed is listed here; none of it showed any result of the bank of monitors. (1) The frozen code, the design document and the keys of `result_r2.json` were read, and the values of a few detectors were printed (the power of detector a at bias drift k=16, and of c1 and du at gap 2); the bank was therefore built knowing that the position detectors do not see bias drift and the velocity detector does, so the supplement should describe it as post hoc and not as a confirmatory test designed in advance. (2) The jsonl header fields of the fault worlds (`t_eff0`, `t_stat0`) and the number of cells were read, and one fault world and one calibration world were loaded to measure the reading time (only the number of rows was printed, no values). (3) The distribution of the number of updates within the window was looked at only in the calibration and check group worlds (minimum 872). The window set and the way thresholds are taken did not depend on the results in the fault cells.
- After the first run, to find out why the intervals of the velocity bank are wide, a column of "threshold held fixed" sensitivity intervals was added (see §5) and the analysis was rerun. After the rerun all main columns were identical to the first run item by item (0 differences in the program comparison); this column was added afterwards, is labeled in the tables, and does not change any quantity fixed earlier.

Choices of the paper and of the script, by column:

| Faithful to the paper (Quartararo and Langel 2022) | The script's own choices |
|---|---|
| The statistic is the sum of the NIS of the most recent k updates (§3.3 Eq. 5); m×k degrees of freedom | Window set 1, 2, 4, …, 512 (the paper uses integer multiples of B, with the example of linear steps B=10, N=60; Fig. 3 is N=4, B=2); N=9 |
| An alarm is raised when any monitor exceeds its threshold (§3.4 Eq. 8) | Nominal levels 0.05 and 0.10; T1 treats the nominal level as the Pfa of every epoch (the paper's operating point is 1e-5 per epoch, §6) |
| Pfa_i = Pfa_req/(N+1), where N+1 includes the snapshot (Eqs. 6, 7); thresholds from the inverse χ² function (Eq. 4) | N_REF=1000 for T2; the "one common quantile q" approach for the T3 empirical threshold |
| The snapshot monitor is always included (§3.4) | Windows do not cross t_stat0/t_eff0 (the paper's bank keeps accumulating, so innovations from before the fault onset stay in the window); only updates with status==1 are collected |

## 3. Verification: the flagged shares of Analysis 2 reproduce the frozen analysis item by item

Method: reconstruct with the frozen `R.unpaired_eval` and the frozen file-reading function, using the same thresholds and windows; compare item by item with `result_r2.json`; in addition, automatically parse Tables 6.2 and 6.4 of `report_r2.md` (two decimals) and compare 41 levels for each of the four detectors a, du, c1 and c3 (N=60), with **0 mismatches**.

| Detector | Threshold: max relative difference | Check-group false-alarm rate: max absolute difference | Flagged share: max absolute difference | Interval endpoints: max absolute difference | Levels compared |
|---|---|---|---|---|---|
| a | 0 | 0 | 0 | 0 | 41 |
| du | 0 | 0 | 0 | 0 | 41 |
| c1 | 0 | 0 | 0 | — | 41 |
| c3 N=60 | 0 | 0 | 0 | — | 41 |
| c3 N=30, 300 | 0 | 0 | 0 | — | 41 |

(The frozen analysis has no intervals for c1 and c3, so only point estimates are compared. A 0 in the table means the values are exactly equal.) Item-by-item comparison at key levels (this run / frozen):

| Level | a: this run / frozen | c1: this run / frozen | c3 N=60: this run / frozen | du: this run / frozen |
|---|---|---|---|---|
| biasdrift:3 | 0.1176 / 0.1176 | 0.0588 / 0.0588 | 0.0686 / 0.0686 | 0.0490 / 0.0490 |
| biasdrift:6 | 0.1176 / 0.1176 | 0.0490 / 0.0490 | 0.0686 / 0.0686 | 0.0392 / 0.0392 |
| biasdrift:16 | 0.0882 / 0.0882 | 0.0980 / 0.0980 | 0.0784 / 0.0784 | 1.0000 / 1.0000 |
| gap:2 | 0.0980 / 0.0980 | 0.0588 / 0.0588 | 0.0686 / 0.0686 | 0.2843 / 0.2843 |
| gap:4 | 0.0784 / 0.0784 | 0.0784 / 0.0784 | 0.0686 / 0.0686 | 0.9902 / 0.9902 |
| delay:0.3 | 0.0882 / 0.0882 | 0.0686 / 0.0686 | 0.0686 / 0.0686 | 0.0686 / 0.0686 |
| delay:0.5 | 0.0980 / 0.0980 | 0.0588 / 0.0588 | 0.0686 / 0.0686 | 0.5098 / 0.5098 |
| qscale:0.3 | 0.1373 / 0.1373 | 0.1176 / 0.1176 | 0.0980 / 0.0980 | 0.8431 / 0.8431 |
| qscale:0.1 | 0.2745 / 0.2745 | 0.3235 / 0.3235 | 0.2843 / 0.2843 | 1.0000 / 1.0000 |
| rscale:4 | 1.0000 / 1.0000 | 1.0000 / 1.0000 | 1.0000 / 1.0000 | 1.0000 / 1.0000 |
| lever:16 | 0.7549 / 0.7549 | 0.7843 / 0.7843 | 0.8529 / 0.8529 | 0.0392 / 0.0392 |
| offset:16 | 0.0980 / 0.0980 | 0.0588 / 0.0588 | 0.0686 / 0.0686 | 0.0294 / 0.0294 |
| delay:0.001 | 0.0980 / 0.0980 | 0.0588 / 0.0588 | 0.0686 / 0.0686 | 0.0294 / 0.0294 |

Note: this verification uses the same frozen functions and the same data, so what it shows is that "data reading, A3 screening, windows, thresholds and resampling indices are all consistent with the frozen analysis", not that the algorithm was independently rewritten. The flagged shares of the fault runs obtained from a separate paired computation (not going through `unpaired_eval`) are also identical to the frozen values (maximum difference 0); the point estimates for detector a also agree with an earlier scratch computation (for example bias drift k=16: 0.088 / 0.127; that scratch computation was used only as a reference for the method, and the results are from this recomputation). In addition, the key cells were recomputed with independently written reading and statistics code, and the numbers agree.

## 4. Results of Analysis 2: excess flagged share of the existing detectors

Format: flagged share of fault runs / flagged share of twins / difference [95% interval]. n = 102 worlds (in the table, the four detectors have 102 at every level, with none lost to failed initialization; for c3 N=300, at the colorR and rscale:4 levels a few runs are excluded because they have fewer than 300 updates, and n is 95 to 101, see `excess_flags.json`). Check-group false-alarm rates: a 0.077 (init), 0.066 (bias); du 0.059, 0.055; c1 0.055, 0.048; c3(60) 0.048, 0.048.

| Level | a: flagged/twin/difference [interval] | c1 CUSUM | c3 N=60 | du velocity |
|---|---|---|---|---|
| bias drift k=3 | 0.118 / 0.127 / -0.010 [-0.029, +0.020] | 0.059 / 0.059 / +0.000 [-0.020, +0.020] | 0.069 / 0.069 / +0.000 [+0.000, +0.020] | 0.049 / 0.020 / +0.029 [+0.000, +0.147] |
| bias drift k=6 | 0.118 / 0.127 / -0.010 [-0.029, +0.020] | 0.049 / 0.059 / -0.010 [-0.020, +0.029] | 0.069 / 0.069 / +0.000 [-0.010, +0.020] | 0.039 / 0.020 / +0.020 [+0.000, +0.902] |
| bias drift k=16 | 0.088 / 0.127 / -0.039 [-0.088, +0.020] | 0.098 / 0.059 / +0.039 [+0.000, +0.078] | 0.078 / 0.069 / +0.010 [-0.020, +0.029] | 1.000 / 0.020 / +0.980 [+0.824, +1.000] |
| IMU gap 2 s | 0.098 / 0.098 / +0.000 [-0.029, +0.029] | 0.059 / 0.059 / +0.000 [+0.000, +0.039] | 0.069 / 0.069 / +0.000 [-0.010, +0.020] | 0.284 / 0.029 / +0.255 [+0.088, +0.941] |
| IMU gap 4 s | 0.078 / 0.098 / -0.020 [-0.059, +0.029] | 0.078 / 0.059 / +0.020 [-0.020, +0.069] | 0.069 / 0.069 / +0.000 [-0.069, +0.020] | 0.990 / 0.029 / +0.961 [+0.549, +0.990] |
| delay 0.3 s | 0.088 / 0.098 / -0.010 [-0.039, +0.010] | 0.069 / 0.059 / +0.010 [-0.010, +0.039] | 0.069 / 0.069 / +0.000 [-0.049, +0.020] | 0.069 / 0.029 / +0.039 [+0.000, +0.657] |
| delay 0.5 s | 0.098 / 0.098 / +0.000 [-0.039, +0.010] | 0.059 / 0.059 / +0.000 [-0.020, +0.039] | 0.069 / 0.069 / +0.000 [-0.039, +0.029] | 0.510 / 0.029 / +0.480 [+0.118, +0.922] |
| Q ratio 0.3 | 0.137 / 0.098 / +0.039 [-0.029, +0.098] | 0.118 / 0.059 / +0.059 [+0.000, +0.137] | 0.098 / 0.069 / +0.029 [-0.029, +0.088] | 0.843 / 0.029 / +0.814 [+0.206, +0.990] |
| Q ratio 0.1 | 0.275 / 0.098 / +0.176 [+0.020, +0.333] | 0.324 / 0.059 / +0.265 [+0.147, +0.422] | 0.284 / 0.069 / +0.216 [+0.039, +0.363] | 1.000 / 0.029 / +0.971 [+0.902, +1.000] |
| Positive control R ratio 1/16 (rscale:4) | 1.000 / 0.098 / +0.902 [+0.814, +0.961] | 1.000 / 0.059 / +0.941 [+0.873, +1.000] | 1.000 / 0.069 / +0.931 [+0.814, +0.980] | 1.000 / 0.029 / +0.971 [+0.912, +1.000] |
| Positive control lever arm 16 m | 0.755 / 0.098 / +0.657 [+0.451, +0.824] | 0.784 / 0.059 / +0.725 [+0.578, +0.863] | 0.853 / 0.069 / +0.784 [+0.647, +0.892] | 0.039 / 0.029 / +0.010 [-0.010, +0.049] |
| Negative control offset 16 m | 0.098 / 0.098 / +0.000 [+0.000, +0.000] | 0.059 / 0.059 / +0.000 [+0.000, +0.000] | 0.069 / 0.069 / +0.000 [+0.000, +0.000] | 0.029 / 0.029 / +0.000 [+0.000, +0.000] |
| Negative control delay 1 ms | 0.098 / 0.098 / +0.000 [+0.000, +0.000] | 0.059 / 0.059 / +0.000 [+0.000, +0.000] | 0.069 / 0.069 / +0.000 [+0.000, +0.000] | 0.029 / 0.029 / +0.000 [+0.000, +0.010] |
| Baseline (fault-free runs of the fault worlds) | 0.098 / (same) | 0.059 / (same) | 0.069 / (same) | 0.029 / (same) |
Observations (descriptive, no inference):
- For bias drift, IMU gap, and delay 0.3/0.5 s, the differences of the three position detectors a, c1 and c3 all lie between −0.04 and +0.04, and all intervals contain 0 (for c1 at bias drift k=16 it is [+0.000, +0.078], with the lower end touching 0).
- Q ratio 0.1: the differences of the three position detectors are all positive (+0.18, +0.27, +0.22), and the intervals do not contain 0; for Q ratio 0.3 the differences are +0.04, +0.06, +0.03, and the intervals contain 0 (the lower end for c1 is +0.000).
- Velocity NIS (du) has a positive excess at bias drift k=16 (+0.98), gap 4 s (+0.96), Q ratio 0.1/0.3, and delay 0.5 s; for bias drift k=3 and 6 the point estimates are only +0.02 to +0.03, but the upper bound is very wide (for k=6 the interval is [0.000, 0.902]).
- For the positive control R ratio 1/16 the differences of the four detectors are +0.90 to +0.97; for lever arm 16 m they are +0.66 to +0.78 for the three position detectors and +0.01 for du. The differences of the negative controls offset and delay 1 ms are 0 (for offset the flags are identical to the twins in all 102 worlds).
- For the remaining levels (all 41), see `excess_flags.txt`.

## 5. Results of Analysis 1: the Quartararo and Langel style bank of monitors

### 5.1 False-alarm rates (calibration group and check group; intervals are 95% resampling intervals)

The nominal levels 0.05 and 0.10 are the share of runs in which "the whole bank alarms at any time within a run"; the T1/T2 theoretical thresholds do not carry this guarantee at the run level, and the table below lists this as it is.

| Setting | init calibration group | init check group [interval] | bias calibration group | bias check group [interval] | q (init/bias) |
|---|---|---|---|---|---|
| theory_epoch / nominal 0.05 / pos | 0.996 | 0.996 [0.989, 1.000] | 0.996 | 0.996 [0.989, 1.000] |  |
| theory_epoch / nominal 0.05 / vel | 0.956 | 0.974 [0.960, 0.989] | 0.952 | 0.963 [0.945, 0.982] |  |
| theory_epoch / nominal 0.10 / pos | 1.000 | 1.000 [1.000, 1.000] | 1.000 | 1.000 [1.000, 1.000] |  |
| theory_epoch / nominal 0.10 / vel | 0.985 | 0.996 [0.989, 1.000] | 0.985 | 0.996 [0.989, 1.000] |  |
| theory_bonf / nominal 0.05 / pos | 0.665 | 0.643 [0.581, 0.710] | 0.654 | 0.621 [0.562, 0.680] |  |
| theory_bonf / nominal 0.05 / vel | 0.871 | 0.886 [0.842, 0.926] | 0.864 | 0.868 [0.827, 0.904] |  |
| theory_bonf / nominal 0.10 / pos | 0.706 | 0.684 [0.621, 0.746] | 0.691 | 0.669 [0.614, 0.724] |  |
| theory_bonf / nominal 0.10 / vel | 0.871 | 0.886 [0.846, 0.926] | 0.864 | 0.868 [0.831, 0.904] |  |
| empirical / nominal 0.05 / pos | 0.026 | 0.029 [0.018, 0.118] | 0.026 | 0.029 [0.022, 0.118] | 0.9963/0.9963 |
| empirical / nominal 0.05 / vel | 0.048 | 0.051 [0.033, 0.121] | 0.044 | 0.062 [0.044, 0.110] | 0.9631/0.9557 |
| empirical / nominal 0.10 / pos | 0.096 | 0.096 [0.051, 0.158] | 0.099 | 0.099 [0.059, 0.162] | 0.9815/0.9815 |
| empirical / nominal 0.10 / vel | 0.099 | 0.092 [0.074, 0.169] | 0.099 | 0.107 [0.088, 0.162] | 0.9188/0.9262 |
- Theoretical threshold (T1, using the nominal 0.05/0.10 as the Pfa of every epoch): almost every run is flagged (0.95–1.00). The Pfa of the Quartararo and Langel paper is a per-epoch probability, with an operating point of 1e-5; the 0.05/0.10 taken here is not the paper's operating point, and a run has about 1,000 epochs.
- Theoretical threshold (T2, with a further Bonferroni correction over the number of epochs): 0.62–0.71 for position and 0.86–0.89 for velocity, far above the nominal 0.05/0.10. This is not an error in the degrees of freedom, the skipped updates, or the window handling, on the following grounds: (1) The degrees of freedom are correct: the mean of "sliding sum ÷ degrees of freedom 2k" in the calibration group is 0.618 for every window from k=1 to 512 (about half of the NIS mean of 1.23); if the degrees of freedom were off by a factor of two it would be 1.24 or 0.31; on average this filter is conservative against χ²(2). (2) Few updates are skipped by the gate: per run on average 12.6 are skipped, 1.0 is force-accepted, and 1163 are accepted. (3) The premise of §3.3 of the Quartararo and Langel paper is that the innovations are uncorrelated in time, whereas here the lag-1 autocorrelation of the innovations is 0.355 and the scale of NIS varies over time; the local average over short to medium windows is often far above the global average (the median of the per-run maximum at k=64 divided by 2k is 1.385, while the ratio averaged over all sliding sums is only 0.618), and the cumulative sums are sensitive to this. (4) With the paper's own operating point (Pfa=1e-5 per epoch, 1e-6 per monitor), the baseline runs of the calibration and check groups are still flagged at 0.57 (position) and 0.88 (velocity); if the innovations were white and χ², about 0.012 would be expected. The alarms come mainly from k=4 to k=32: the share of per-run maxima of each monitor in the calibration group that exceed the T2 threshold (k=1 to 512) is 0.000, 0.210, 0.474, 0.544, 0.537, 0.482, 0.243, 0.088, 0.026, 0.004; k=1 never alarms (see §6, point 5).
- Empirical threshold (T3): check-group false-alarm rates are 0.029 for position at nominal 0.05, 0.096/0.099 at nominal 0.10; for velocity 0.051–0.062 at nominal 0.05 and 0.092–0.107 at nominal 0.10. Position at nominal 0.05 is on the conservative side (the calibration group has only 0.026): the bisection looks for the smallest q with "≤ nominal", and with 272 runs and 10 highly correlated monitors the rate jumps in steps, so when it jumps past 0.05 it can only stop at 0.026. This is a consequence of the rule fixed earlier and was not changed.

### 5.2 Key levels: empirical threshold, nominal 0.05

Format: flagged share / twin flagged share / difference [interval, thresholds recalibrated in every resample] {sensitivity interval: thresholds held fixed at the values of the full calibration group, resampling only trajectories; a column added afterwards}.

| Level | Window | Position flagged/twin/difference [interval] {[fixed-threshold interval]} | Velocity flagged/twin/difference [interval] {[fixed-threshold interval]} |
|---|---|---|---|
| bias drift k=3 | bias | 0.098 / 0.088 / +0.010 [-0.039, +0.059] {[-0.020, +0.039]} | 0.049 / 0.049 / +0.000 [-0.020, +0.078] {[+0.000, +0.000]} |
| bias drift k=6 | bias | 0.118 / 0.088 / +0.029 [-0.029, +0.069] {[-0.010, +0.069]} | 0.039 / 0.049 / -0.010 [-0.020, +0.461] {[-0.059, +0.029]} |
| bias drift k=16 | bias | 0.118 / 0.088 / +0.029 [-0.039, +0.078] {[-0.020, +0.078]} | 1.000 / 0.049 / +0.951 [+0.176, +1.000] {[+0.853, +1.000]} |
| IMU gap 2 s | init | 0.078 / 0.088 / -0.010 [-0.049, +0.039] {[-0.029, +0.000]} | 0.137 / 0.029 / +0.108 [+0.069, +0.804] {[+0.039, +0.186]} |
| IMU gap 4 s | init | 0.088 / 0.088 / -0.000 [-0.059, +0.029] {[-0.029, +0.029]} | 0.755 / 0.029 / +0.725 [+0.206, +0.971] {[+0.637, +0.804]} |
| delay 0.3 s | init | 0.088 / 0.088 / +0.000 [-0.049, +0.069] {[-0.029, +0.029]} | 0.049 / 0.029 / +0.020 [-0.020, +0.461] {[-0.029, +0.088]} |
| delay 0.5 s | init | 0.118 / 0.088 / +0.029 [-0.039, +0.069] {[-0.010, +0.078]} | 0.216 / 0.029 / +0.186 [+0.059, +0.765] {[+0.049, +0.353]} |
| Q ratio 0.3 | init | 0.127 / 0.088 / +0.039 [-0.059, +0.069] {[-0.010, +0.098]} | 0.176 / 0.029 / +0.147 [+0.088, +0.931] {[+0.039, +0.275]} |
| Q ratio 0.1 | init | 0.265 / 0.088 / +0.176 [+0.049, +0.333] {[+0.010, +0.353]} | 1.000 / 0.029 / +0.971 [+0.324, +0.980] {[+0.941, +1.000]} |
| Positive control R ratio 1/16 (rscale:4) | init | 1.000 / 0.088 / +0.912 [+0.814, +0.931] {[+0.853, +0.961]} | 1.000 / 0.029 / +0.971 [+0.676, +0.980] {[+0.941, +1.000]} |
| Positive control lever arm 16 m | init | 0.922 / 0.088 / +0.833 [+0.716, +0.882] {[+0.745, +0.912]} | 0.039 / 0.029 / +0.010 [-0.020, +0.039] {[+0.000, +0.029]} |
| Negative control offset 16 m | init | 0.088 / 0.088 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} | 0.029 / 0.029 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} |
| Negative control delay 1 ms | init | 0.088 / 0.088 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} | 0.029 / 0.029 / +0.000 [-0.010, +0.000] {[+0.000, +0.000]} |
| Baseline (fault-free runs of the fault worlds) | init | 0.088 / 0.088 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} | 0.029 / 0.029 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} |
### 5.3 Key levels: empirical threshold, nominal 0.10

| Level | Window | Position flagged/twin/difference [interval] {[fixed-threshold interval]} | Velocity flagged/twin/difference [interval] {[fixed-threshold interval]} |
|---|---|---|---|
| bias drift k=3 | bias | 0.186 / 0.157 / +0.029 [-0.039, +0.059] {[-0.010, +0.069]} | 0.157 / 0.137 / +0.020 [-0.029, +0.088] {[-0.020, +0.059]} |
| bias drift k=6 | bias | 0.167 / 0.157 / +0.010 [-0.049, +0.069] {[-0.039, +0.069]} | 0.353 / 0.137 / +0.216 [-0.049, +0.510] {[+0.137, +0.304]} |
| bias drift k=16 | bias | 0.176 / 0.157 / +0.020 [-0.029, +0.088] {[-0.029, +0.069]} | 1.000 / 0.137 / +0.863 [+0.765, +0.951] {[+0.735, +0.961]} |
| IMU gap 2 s | init | 0.186 / 0.157 / +0.029 [-0.039, +0.059] {[-0.010, +0.069]} | 0.755 / 0.137 / +0.618 [+0.167, +0.794] {[+0.500, +0.716]} |
| IMU gap 4 s | init | 0.137 / 0.157 / -0.020 [-0.059, +0.020] {[-0.049, +0.000]} | 1.000 / 0.137 / +0.863 [+0.716, +0.912] {[+0.725, +0.961]} |
| delay 0.3 s | init | 0.176 / 0.157 / +0.020 [-0.020, +0.069] {[-0.020, +0.059]} | 0.382 / 0.137 / +0.245 [-0.020, +0.529] {[+0.088, +0.422]} |
| delay 0.5 s | init | 0.167 / 0.157 / +0.010 [-0.029, +0.059] {[-0.020, +0.039]} | 0.706 / 0.137 / +0.569 [+0.216, +0.765] {[+0.382, +0.755]} |
| Q ratio 0.3 | init | 0.147 / 0.157 / -0.010 [-0.059, +0.069] {[-0.069, +0.059]} | 0.990 / 0.137 / +0.853 [+0.108, +0.882] {[+0.716, +0.951]} |
| Q ratio 0.1 | init | 0.353 / 0.157 / +0.196 [+0.078, +0.343] {[+0.078, +0.333]} | 1.000 / 0.137 / +0.863 [+0.745, +0.951] {[+0.725, +0.961]} |
| Positive control R ratio 1/16 (rscale:4) | init | 1.000 / 0.157 / +0.843 [+0.755, +0.912] {[+0.765, +0.922]} | 1.000 / 0.137 / +0.863 [+0.745, +0.951] {[+0.725, +0.961]} |
| Positive control lever arm 16 m | init | 0.931 / 0.157 / +0.775 [+0.676, +0.863] {[+0.686, +0.863]} | 0.157 / 0.137 / +0.020 [-0.039, +0.039] {[+0.000, +0.059]} |
| Negative control offset 16 m | init | 0.157 / 0.157 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} | 0.137 / 0.137 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} |
| Negative control delay 1 ms | init | 0.157 / 0.157 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} | 0.137 / 0.137 / +0.000 [-0.020, +0.000] {[+0.000, +0.000]} |
| Baseline (fault-free runs of the fault worlds) | init | 0.157 / 0.157 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} | 0.137 / 0.137 / +0.000 [+0.000, +0.000] {[+0.000, +0.000]} |
Observations (descriptive):
- Position NIS bank: for bias drift (k=3, 6, 16), IMU gap (2, 4 s), delay (0.3, 0.5 s) and Q ratio 0.3, the point estimates of the difference lie between −0.02 and +0.04, and all intervals contain 0; for Q ratio 0.1 the difference is +0.18 (nominal 0.05) and +0.20 (nominal 0.10), and the intervals do not contain 0. For the positive controls (R ratio 1/16, lever arm 16 m) the differences are +0.78 to +0.91.
- Velocity NIS bank: for bias drift k=16, IMU gap 4 s and Q ratio 0.1, the difference is +0.7 or more under both nominal levels; for IMU gap 2 s, delay 0.5 s and Q ratio 0.3 the difference is positive, but its size and interval vary greatly with the nominal level (for example IMU gap 2 s: +0.11 at nominal 0.05 and +0.62 at nominal 0.10); for bias drift k=3 and k=6 the difference at nominal 0.05 is close to 0. The velocity bank has no excess for lever arm 16 m (+0.01, +0.02).
- Compared with the single position detectors (§4): among the 41 levels, those where the interval of the position bank does not contain 0 are lever 4/8/16, colorR 5, Q ratio 0.1 and 10, and rscale 0.5/1.5/2.5/4; of these, the difference for Q ratio 10 is negative (−0.06, −0.08: the flagged share is lower than that of the twins), and the difference for rscale 0.5 is also negative (−0.09, −0.16), where the intervals of a, c1 and c3 contain 0; a, c1 and c3 each have a few more colorR levels (intervals not containing 0); the difference +0.18/+0.20 for Q ratio 0.1 is close to the +0.27 and +0.22 of c1 and c3.

### 5.4 Negative controls and baseline

The differences for offset 16 m and delay 1 ms are 0 for both the position and the velocity bank at both nominal levels (the interval is [0, 0] or [−0.010, 0]). The flagged share in the baseline row is the same as that of the twins. For the complete set of 41 levels and 12 settings (including the excess of the theoretical thresholds), see `bank_flags.txt`.

## 6. Inconsistencies and limitations

1. **The flagged share of the twins is higher than that of the calibration/check groups.** The share of the fault-free runs of the fault worlds (seeds 3003–3008) that are flagged: for the position bank at nominal 0.05 it is 0.088, but 0.026 for the calibration group and 0.029 for the check group; for detector a it is 0.098 (init) and 0.127 (bias), against 0.077 and 0.066 for the check group. For du it is the other way round (twins 0.029, check group 0.059). The data are simply like this (position bank, nominal 0.05: the fault-free runs of the fault worlds 9/102 against a combined 15/544 for the calibration and check groups), and the cause has not been found; the two come from worlds of different modes (the jsonl header `mode` is formal against baseline), but the existing data cannot tell whether this is related. n = 102 with 17 trajectory clusters; this difference was not tested; it does not affect how the "difference" is computed (the difference is paired within the same world), but it means that the absolute flagged share of the twins and the false-alarm rate cannot be compared directly with each other.
2. **Width of the resampling intervals.** The interval takes "thresholds recalibrated in every resample" as the main one (consistent with `boot_power` of the frozen analysis, answering "what happens if a different set of trajectories is used for calibration and checking"); the "threshold held fixed" interval is only a sensitivity (it contains only the sampling uncertainty of the fault worlds, conditional on the thresholds calibrated this time, and is necessarily narrower). Under recalibration the intervals of the velocity bank are wide and asymmetric (for example bias drift k=16, nominal 0.05: point estimate +0.951, interval [+0.176, +1.000]; with threshold held fixed [+0.853, +1.000]). Where the width comes from (the result of a separate check): at nominal 0.05, the velocity runs flagged in the calibration group number 13 in total and come from only 4 trajectories (6, 3, 3 and 1 per trajectory), with the other 13 trajectories at 0; velocity NIS has no gate, and the median of the per-run maximum at k=1 is 29.4, the largest 1946. When a resample misses those few trajectories, the threshold drops sharply, the flagged shares of the faults and of the twins rise together, and the difference changes with them. The flagged calibration-group runs of the position bank (7 in number) are spread over 6 trajectories, and this phenomenon does not occur; but the q≈0.996 at position nominal 0.05 means that the threshold is close to the second largest of the 272 calibration-run maxima and also depends heavily on very few runs; the upper bound of the check-group false-alarm interval is affected by the same phenomenon (position nominal 0.05: 0.029 [0.018, 0.118]).
3. **The step-like behavior of the empirical threshold** (§5.1) means that the actual calibration false-alarm rate of the position bank at nominal 0.05 is only 0.026 (near q≈0.9963, 7 runs are flagged in the calibration group, and the next step down is 14, 0.051 > 0.05); nominal 0.10 is close to nominal. This makes the flagged share of the position bank low (less sensitive), and its check-group false-alarm rate of 0.029 is lower than that of a (0.077), c1 (0.055) and c3 (0.048), so it is not a comparison at the same false-alarm rate; the false-alarm rate at nominal 0.10 (0.096), together with it, brackets those detectors.
4. **The 512 window cannot be computed for every run.** Before reading the fault runs, 512 was confirmed usable from the minimum number of updates in the calibration/check groups, 872, but in the fault worlds 44 runs (rscale:4 15 runs, colorR:5 9 runs, colorR:15 8 runs, colorR:45 8 runs, colorR:120 4 runs) have fewer than 512 accepted updates within the statistics window (of which 11 have fewer than 256 and 2 fewer than 128), so 57 monitor cells (those among k=128, 256, 512 that are too long) are not evaluated and cannot alarm; the other monitors are evaluated as usual. Upper bound of the effect (recomputing without k=512): only the position-bank flagged share of colorR:5 drops from 0.363 to 0.343, so the flagged share is low by about 0.02 at most; colorR:15/45/120 and rscale:4 do not change (0.225, 0.137, 0.118, 1.000). Apart from rscale:4, none of these levels is in the key-level tables.
5. **The snapshot monitor of the position bank is in effect a copy of the gate.** The innovation gate truncates the accepted position NIS at `GATE_NIS = the 1−1e-4 quantile of χ²(2) = 18.4207` (`src/coast/c2.py`), and the NIS of an accepted update cannot exceed it. The empirical thresholds for k=1 of the position bank are 18.399 (nominal 0.05) and 18.356 (nominal 0.10), only about 0.02 below the gate; k=1 of T2 is 24.4, above the gate, and never alarms; only k=1 of T1 (10.6) can alarm. Therefore in the position bank's "snapshot + 9 cumulative monitors", the information comes from the 9 cumulative monitors. Velocity NIS has no gate and is not affected.
6. **For the theoretical thresholds** (§5.1) the false-alarm rates are far from nominal, so the excess flagged shares of T1 and T2 do not have the meaning of "nominal α" and serve only for comparison.
7. **The twin flagged shares of detector a differ between the bias and init windows** (0.127 against 0.098) because the bias window uses the base run's own `t_eff0`, as in the frozen analysis.
8. **Execution resources.** A single process, with numpy/BLAS using multiple threads; wall-clock time about 1 minute, CPU about 4–5 minutes; no multiple processes were started.
9. Within the bank, the resampling indices are determined by (config, window), and different levels within the same bank share the same resample, so the intervals of different levels are correlated with each other.
10. These are descriptions of 102 fault worlds (17 trajectories × 6 seeds); there is no multiple-comparison correction, and no hypothesis tests were done.

## 7. Rerun

```
python -I scripts/r2_posthoc_bank.py   --summaries <per-run summaries> --out-dir <output directory>
python -I scripts/r2_posthoc_excess.py --summaries <per-run summaries> --out-dir <output directory>
```
Both scripts need the per-run summaries of Experiment 2 (available from the author on request, not in this repository; for the format see `data/README.md`), or the author's world files (`--worlds`). About 1 minute each. Both scripts are single-process and read the worlds one by one; the results are deterministic (the second rerun was identical to the first item by item).
