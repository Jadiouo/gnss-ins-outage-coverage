# Validity gates

Gates are checks, fixed in the design before the run, that decide whether a set of results may be analysed or whether a statistic may be used for a verdict. They are
reported whatever their result.

## Experiment 2

Machine-generated record: `results/exp2/report_r2.md` (Section 1, "Validity gates") and `results/exp2/result_r2.json` (key `gates`, `v4`). The tables below are the
corresponding tables of Online Resource 1 (Tables S2.1 to S2.4 of the working version of the file), with trajectories numbered 1 to 17 and noise days 1 to 8.

### Overall

| Gate | Status | Detail |
|:---|:---|:---|
| V0 completeness | PASS | fault worlds expected 102, fault-free worlds expected 544; missing worlds 0; missing cells 0; cells per fault world 100, per fault-free world 6 |
| V1 freeze and regression | PASS | 646 worlds, identical identity fields (manifest sha256 c41b4ab7febf..., python 3.12.3, numpy 2.5.4, scipy 1.18.1, tend, noise-pool digest, R-table and t_off sha256); file sizes / sha256 match the .done records |
| V2 series self-consistency | PASS | 13,464 runs checked, 0 failing, 0 without series; largest relative difference: window means 3.9e-08 (limit 1e-6), position NIS 2.3e-07 (limit 1e-5), velocity NIS 9.7e-07 (limit 1e-5), rho 5.9e-07 in 13,464 runs (limit 1e-5) |
| V3 baseline health | PASS | 646 fault-free runs with calibrated R: 30 s coverage 0.913 (limits 0.70 to 0.99), mean NIS 1.240 (0.3 to 3.0), initialization pass rate 1.000 (0.95 to 1.00) |
| V4 false alarms | 165 of 184 pass | per statistic and window, band 0.02 to 0.10 on the false-alarm check group (Table S2.2); the statistics that fail are listed in Table S2.3 and are not used for any verdict |
| V5 positive controls | PASS | lower bound of d (D1) above 0.2: R ratio 1/2.25 3.76, R ratio 1/6.25 11.35, R ratio 1/16 18.30, lever arm 8 m 1.83, lever arm 16 m 3.84; unpaired position-NIS power at least 0.8: R ratio 1/2.25 0.84, R ratio 1/16 1.00 |
| V6 noise-day effect (descriptive) | does not block | Table S2.4 |
| Overall | ANALYSED | no gate failed; the statistics that failed V4 are excluded from every verdict |

V1 and V2 need the world files (hashes of the files, the per-update series) and cannot be recomputed from the per-run summaries; V0, V3, V4 and V5 can, with the summaries
(available from the author on request; `python -I scripts/recompute_exp2.py` reproduces them, see the README).

### V4: false-alarm rate of every statistic and window (band 0.02 to 0.10)

Of 184 combinations of a statistic and a window, 165 are in the band; 7 are outside it and 12 have no defined rate. The 19 that are not in the band are used for no verdict.

| Statistic | Setting | FA init window | V4 init | FA bias window | V4 bias | n (runs or pairs) |
|:---|:---|---:|:---|---:|:---|---:|
| position NIS, run mean (unpaired), two-sided |  | 0.077 | pass | 0.066 | pass | 272 |
| position NIS, run mean (unpaired), one-sided upward |  | 0.055 | pass | 0.051 | pass | 272 |
| position NIS, run mean (unpaired), one-sided downward |  | 0.055 | pass | 0.066 | pass | 272 |
| velocity NIS, run mean (unpaired, one-sided) |  | 0.059 | pass | 0.055 | pass | 272 |
| velocity NIS, run mean (unpaired), two-sided |  | 0.048 | pass | 0.048 | pass | 272 |
| residual statistic J^EN, run mean (unpaired) |  | 0.070 | pass | 0.066 | pass | 272 |
| residual statistic J^full, run mean (unpaired) |  | 0.077 | pass | 0.059 | pass | 272 |
| position NIS, run mean (paired), two-sided |  | 0.052 | pass | 0.051 | pass | 4,080 |
| along-track innovation mean (paired) |  | 0.047 | pass | 0.048 | pass | 4,080 |
| correlation of NIS with speed (paired) |  | 0.075 | pass | 0.105 | FAIL | 4,080 |
| velocity NIS, run mean (paired, one-sided) |  | 0.050 | pass | 0.055 | pass | 4,080 |
| velocity NIS, run mean (paired), two-sided |  | 0.081 | pass | 0.069 | pass | 4,080 |
| CUSUM upward, date-referenced | kappa = 0.01 sigma0; y = position NIS | 0.044 | pass | 0.040 | pass | 272 |
| CUSUM upward, date-referenced | kappa = 0.02 sigma0; y = position NIS | 0.037 | pass | 0.033 | pass | 272 |
| CUSUM upward, date-referenced | kappa = 0.05 sigma0; y = position NIS | 0.037 | pass | 0.037 | pass | 272 |
| CUSUM upward, date-referenced | kappa = 0.1 sigma0; y = position NIS | 0.033 | pass | 0.044 | pass | 272 |
| CUSUM upward, date-referenced | kappa = 0.25 sigma0; y = position NIS | 0.040 | pass | 0.040 | pass | 272 |
| CUSUM upward | kappa = 0.01 sigma0; y = position NIS | 0.059 | pass | 0.048 | pass | 272 |
| CUSUM upward | kappa = 0.01 sigma0; y = position plus velocity NIS (sum) | 0.055 | pass | 0.051 | pass | 272 |
| CUSUM upward | kappa = 0.01 sigma0; y = velocity NIS | 0.055 | pass | 0.055 | pass | 272 |
| CUSUM upward | kappa = 0.02 sigma0; y = position NIS | 0.055 | pass | 0.048 | pass | 272 |
| CUSUM upward | kappa = 0.02 sigma0; y = position plus velocity NIS (sum) | 0.055 | pass | 0.055 | pass | 272 |
| CUSUM upward | kappa = 0.02 sigma0; y = velocity NIS | 0.055 | pass | 0.055 | pass | 272 |
| CUSUM upward | kappa = 0.05 sigma0; y = position NIS | 0.055 | pass | 0.048 | pass | 272 |
| CUSUM upward | kappa = 0.05 sigma0; y = position plus velocity NIS (sum) | 0.055 | pass | 0.059 | pass | 272 |
| CUSUM upward | kappa = 0.05 sigma0; y = velocity NIS | 0.055 | pass | 0.059 | pass | 272 |
| CUSUM upward | kappa = 0.1 sigma0; y = position NIS | 0.051 | pass | 0.048 | pass | 272 |
| CUSUM upward | kappa = 0.1 sigma0; y = position plus velocity NIS (sum) | 0.055 | pass | 0.062 | pass | 272 |
| CUSUM upward | kappa = 0.1 sigma0; y = velocity NIS | 0.055 | pass | 0.062 | pass | 272 |
| CUSUM upward | kappa = 0.25 sigma0; y = position NIS | 0.051 | pass | 0.037 | pass | 272 |
| CUSUM upward | kappa = 0.25 sigma0; y = position plus velocity NIS (sum) | 0.051 | pass | 0.059 | pass | 272 |
| CUSUM upward | kappa = 0.25 sigma0; y = velocity NIS | 0.055 | pass | 0.059 | pass | 272 |
| CUSUM downward | kappa = 0.01 sigma0; y = position NIS | 0.044 | pass | 0.044 | pass | 272 |
| CUSUM downward | kappa = 0.01 sigma0; y = position plus velocity NIS (sum) | 0.051 | pass | 0.037 | pass | 272 |
| CUSUM downward | kappa = 0.01 sigma0; y = velocity NIS | 0.051 | pass | 0.048 | pass | 272 |
| CUSUM downward | kappa = 0.02 sigma0; y = position NIS | 0.044 | pass | 0.044 | pass | 272 |
| CUSUM downward | kappa = 0.02 sigma0; y = position plus velocity NIS (sum) | 0.044 | pass | 0.040 | pass | 272 |
| CUSUM downward | kappa = 0.02 sigma0; y = velocity NIS | 0.040 | pass | 0.040 | pass | 272 |
| CUSUM downward | kappa = 0.05 sigma0; y = position NIS | 0.044 | pass | 0.040 | pass | 272 |
| CUSUM downward | kappa = 0.05 sigma0; y = position plus velocity NIS (sum) | 0.033 | pass | 0.033 | pass | 272 |
| CUSUM downward | kappa = 0.05 sigma0; y = velocity NIS | 0.048 | pass | 0.048 | pass | 272 |
| CUSUM downward | kappa = 0.1 sigma0; y = position NIS | 0.044 | pass | 0.033 | pass | 272 |
| CUSUM downward | kappa = 0.1 sigma0; y = position plus velocity NIS (sum) | 0.051 | pass | 0.048 | pass | 272 |
| CUSUM downward | kappa = 0.1 sigma0; y = velocity NIS | 0.059 | pass | 0.059 | pass | 272 |
| CUSUM downward | kappa = 0.25 sigma0; y = position NIS | 0.062 | pass | 0.055 | pass | 272 |
| CUSUM downward | kappa = 0.25 sigma0; y = position plus velocity NIS (sum) | 0.000 | FAIL | 0.000 | FAIL | 272 |
| CUSUM downward | kappa = 0.25 sigma0; y = velocity NIS | 0.000 | FAIL | 0.000 | FAIL | 272 |
| window minimum | N = 300 updates; y = residual statistic J^EN | 0.059 | pass | 0.051 | pass | 272 |
| window minimum | N = 300 updates; y = residual statistic J^full | 0.040 | pass | 0.048 | pass | 272 |
| window minimum | N = 300 updates; y = position NIS | 0.059 | pass | 0.048 | pass | 272 |
| window minimum | N = 300 updates; y = position plus velocity NIS (sum) | 0.055 | pass | 0.048 | pass | 272 |
| window minimum | N = 300 updates; y = velocity NIS | 0.029 | pass | 0.026 | pass | 272 |
| window minimum | N = 30 updates; y = residual statistic J^EN | 0.033 | pass | 0.040 | pass | 272 |
| window minimum | N = 30 updates; y = residual statistic J^full | 0.029 | pass | 0.029 | pass | 272 |
| window minimum | N = 30 updates; y = position NIS | 0.040 | pass | 0.055 | pass | 272 |
| window minimum | N = 30 updates; y = position plus velocity NIS (sum) | 0.066 | pass | 0.066 | pass | 272 |
| window minimum | N = 30 updates; y = velocity NIS | 0.048 | pass | 0.062 | pass | 272 |
| window minimum | N = 60 updates; y = residual statistic J^EN | 0.048 | pass | 0.048 | pass | 272 |
| window minimum | N = 60 updates; y = residual statistic J^full | 0.044 | pass | 0.044 | pass | 272 |
| window minimum | N = 60 updates; y = position NIS | 0.077 | pass | 0.085 | pass | 272 |
| window minimum | N = 60 updates; y = position plus velocity NIS (sum) | 0.070 | pass | 0.066 | pass | 272 |
| window minimum | N = 60 updates; y = velocity NIS | 0.059 | pass | 0.081 | pass | 272 |
| window maximum, date-referenced | N = 300 updates; y = position NIS | 0.037 | pass | 0.040 | pass | 272 |
| window maximum, date-referenced | N = 30 updates; y = position NIS | 0.077 | pass | 0.081 | pass | 272 |
| window maximum, date-referenced | N = 60 updates; y = position NIS | 0.048 | pass | 0.048 | pass | 272 |
| window maximum | N = 300 updates; y = residual statistic J^EN | 0.048 | pass | 0.044 | pass | 272 |
| window maximum | N = 300 updates; y = residual statistic J^full | 0.059 | pass | 0.051 | pass | 272 |
| window maximum | N = 300 updates; y = position NIS | 0.044 | pass | 0.040 | pass | 272 |
| window maximum | N = 300 updates; y = position plus velocity NIS (sum) | 0.059 | pass | 0.055 | pass | 272 |
| window maximum | N = 300 updates; y = velocity NIS | 0.059 | pass | 0.055 | pass | 272 |
| window maximum | N = 30 updates; y = residual statistic J^EN | 0.055 | pass | 0.059 | pass | 272 |
| window maximum | N = 30 updates; y = residual statistic J^full | 0.055 | pass | 0.051 | pass | 272 |
| window maximum | N = 30 updates; y = position NIS | 0.070 | pass | 0.074 | pass | 272 |
| window maximum | N = 30 updates; y = position plus velocity NIS (sum) | 0.059 | pass | 0.051 | pass | 272 |
| window maximum | N = 30 updates; y = velocity NIS | 0.059 | pass | 0.051 | pass | 272 |
| window maximum | N = 60 updates; y = residual statistic J^EN | 0.044 | pass | 0.044 | pass | 272 |
| window maximum | N = 60 updates; y = residual statistic J^full | 0.051 | pass | 0.055 | pass | 272 |
| window maximum | N = 60 updates; y = position NIS | 0.048 | pass | 0.048 | pass | 272 |
| window maximum | N = 60 updates; y = position plus velocity NIS (sum) | 0.055 | pass | 0.059 | pass | 272 |
| window maximum | N = 60 updates; y = velocity NIS | 0.055 | pass | 0.062 | pass | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.01 sigma0; y = position NIS | 0.026 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.01 sigma0; y = velocity NIS | 0.055 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.02 sigma0; y = position NIS | 0.026 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.02 sigma0; y = velocity NIS | 0.062 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.05 sigma0; y = position NIS | 0.026 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.05 sigma0; y = velocity NIS | 0.055 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.1 sigma0; y = position NIS | 0.018 | FAIL | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.1 sigma0; y = velocity NIS | 0.051 | pass | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.25 sigma0; y = position NIS | 0.015 | FAIL | n/a (no reference segment) | fail | 272 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.25 sigma0; y = velocity NIS | 0.048 | pass | n/a (no reference segment) | fail | 272 |
| two-segment mean difference (late bias drift only) | y = position NIS | 0.066 | pass | n/a (no reference segment) | fail | 272 |
| two-segment mean difference (late bias drift only) | y = velocity NIS | 0.081 | pass | n/a (no reference segment) | fail | 272 |

Statistics that fail V4 or have no defined rate:

| Statistic | Setting | Window | False-alarm rate |
|:---|:---|:---|---:|
| correlation of NIS with speed (paired) | - | bias | 0.105 |
| CUSUM downward | kappa = 0.25 sigma0; y = position plus velocity NIS (sum) | init | 0.000 |
| CUSUM downward | kappa = 0.25 sigma0; y = position plus velocity NIS (sum) | bias | 0.000 |
| CUSUM downward | kappa = 0.25 sigma0; y = velocity NIS | init | 0.000 |
| CUSUM downward | kappa = 0.25 sigma0; y = velocity NIS | bias | 0.000 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.01 sigma0; y = position NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.01 sigma0; y = velocity NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.02 sigma0; y = position NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.02 sigma0; y = velocity NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.05 sigma0; y = position NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.05 sigma0; y = velocity NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.1 sigma0; y = position NIS | init | 0.018 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.1 sigma0; y = position NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.1 sigma0; y = velocity NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.25 sigma0; y = position NIS | init | 0.015 |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.25 sigma0; y = position NIS | bias | n/a (no reference segment in the bias window) |
| CUSUM with in-run reference (late bias drift only) | kappa = 0.25 sigma0; y = velocity NIS | bias | n/a (no reference segment in the bias window) |
| two-segment mean difference (late bias drift only) | y = position NIS | bias | n/a (no reference segment in the bias window) |
| two-segment mean difference (late bias drift only) | y = velocity NIS | bias | n/a (no reference segment in the bias window) |

Reverse check (thresholds from the check group, rate on the calibration group):

| Detector (thresholds from the check group, rate on the calibration group) | init window | bias window |
|:---|---:|---:|
| position NIS, run mean (unpaired) | 0.022 (in band) | 0.033 (in band) |
| position NIS, run mean (paired) | 0.049 (in band) | 0.049 (in band) |
| velocity NIS, run mean (paired, one-sided) | 0.049 (in band) | 0.046 (in band) |
| velocity NIS, run mean (unpaired, one-sided) | 0.037 (in band) | 0.040 (in band) |

### V5: positive controls

| Level | Lower bound of the 95% interval of d (D1) | Above 0.2 |
|:---|---:|---:|
| R ratio 1/2.25 | 3.76 | yes |
| R ratio 1/6.25 | 11.35 | yes |
| R ratio 1/16 | 18.30 | yes |
| lever arm 8 m | 1.83 | yes |
| lever arm 16 m | 3.84 | yes |

| Level | Power of the unpaired position-NIS detector | At least 0.8 |
|:---|---:|---:|
| R ratio 1/2.25 | 0.84 | yes |
| R ratio 1/16 | 1.00 | yes |

### V6: noise-day effect (descriptive; does not block)

| Level (coverage change at 30 s) | Worlds | Noise-day main effect (additive model, drive + noise day) | Seed main effect (drive + seed) |
|:---|---:|:---|:---|
| bias drift k = 16 | 102 | F(7, 78) = 0.11, p = 0.997 | F(5, 80) = 0.25, p = 0.939 |
| IMU gap 4 s | 102 | F(7, 78) = 1.33, p = 0.248 | F(5, 80) = 0.51, p = 0.765 |

## Experiment 1

Experiment 1 had the gates of its design (fault-free baseline against the band of the synthetic pipeline check, frozen initialization gate, regression against the pilot).
Their records are in the machine-generated report `results/exp1/c2_formal_20261025/report_auto.md` (sections 1, 2, 6d, 6e and 9) and, for the synthetic pipeline check,
in `scripts/g0.py` and `tests/`. See `docs/experiment1_tables.md`.
