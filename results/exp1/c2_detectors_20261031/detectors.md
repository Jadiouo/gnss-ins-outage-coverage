POST HOC — not part of C2 §12 preregistration

# C2 other-detector analysis at full scale (2026-10-31)

Seen-after-the-fact analysis, answering the reviewer line 'checking only mean NIS is a straw man'. No p-values; no change to F1/F2. Inferences are marked (inference). Scripts: scripts/c2_detectors.py, c2_detectors_lib.py, c2_detectors_analyze.py; raw output runs/c2_detectors_20261031/out/results.jsonl (not for git).

## Design

- Worlds: 17 drives x fault seeds 1000-1005 (the C2 formal seeds), R = cal, gate on, binned resampler, regular synthetic IMU; ALL 38 grid levels + same-world baseline (no cell subset). Baseline-only seeds 1006-1011 for thresholds. Failed-init cells: 0.
- Detectors (per run, over accepted post-burn-in updates; window 'init' = after init+120 s, 'bias' = after the bias ramp, used for biasdrift as in §12.1): (a) mean NIS; (b) maximum over 30-s trailing windows of the mean NIS; (c) lag-1 autocorrelation of the standardised position innovation (E,N averaged); (d) Ljung-Box Q at fixed lag h = 10 (E,N averaged; Q = n(n+2) sum r_k^2/(n-k), over consecutive accepted updates); (e) bias-estimate 60-s change, mean of squared change in units of the filter's own random-walk sigma q*sqrt(60) (6 components); (f) mean b'P_b^-1 b of the accel+gyro bias estimates.
- Threshold: §12.4 convention. For each detector, pooled seed-pair differences x_a - x_b of fault-free runs of the same drive (12 seeds -> 132 ordered pairs x 17 drives = 2244), 2.5 % per tail (two-sided, primary) or 5 % (one-sided up). Paired power = share of (fault - same-world baseline) differences beyond the threshold; drive mean over 6 seeds; 95 % drive-cluster bootstrap CI (2000 resamples). Exactly 0 = undetectable at this threshold, not 'no effect'.
- Sensitivity: within-donor thresholds (c2_supp item 3 definition: baseline runs centred on their drive mean, all ordered pairs sharing a donor; a fault cell is judged against its own donor's threshold). 'any of (b)-(f), Bonferroni' = union of the five non-NIS detectors each at alpha/5 (0.5 % per tail), so its family-wise false alarm stays near 5 %; the uncorrected union ('any5' in tables/power_all.csv) inflates false alarms (see below) and is not used in the text.

## Thresholds (two-sided half-width, paired units)

| window | nis_mean | w30max | ac1 | lb10 | bias_drift | bias_chi2 |
|---|---|---|---|---|---|---|
| init | 0.87 | 9.65 | 0.241 | 1.26e+03 | 53.6 | 601 |
| bias | 0.865 | 9.72 | 0.241 | 1.17e+03 | 37.2 | 613 |

False-alarm rate on the fault-free seed pairs themselves (in-sample, two-sided; pairs are dependent so this is a consistency check only): init: nis_mean 0.051, w30max 0.051, ac1 0.051, lb10 0.051, bias_drift 0.051, bias_chi2 0.051, any5 0.177, any6 0.215; bias: nis_mean 0.051, w30max 0.051, ac1 0.051, lb10 0.051, bias_drift 0.051, bias_chi2 0.051, any5 0.176, any6 0.219

## 1. Main table: faults whose coverage drop is >= 0.10 (mean d10 or d30 <= -0.10, R=cal, from the formal run), paired two-sided power [95% CI]

| cell | d10 | d30 | mean NIS (a) | 30 s window max NIS (b) | lag-1 autocorr (c) | Ljung-Box Q(10) (d) | bias 60 s change (e) | bias+P chi2 (f) | any of (b)-(f), Bonferroni |
|---|---|---|---|---|---|---|---|---|---|
| delay:0.5 | -0.18 | -0.15 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.08 [0.00,0.19] | 0.06 [0.00,0.16] | 0.06 [0.00,0.18] |
| lever:4 | -0.17 | -0.00 | 0.01 [0.00,0.03] | 0 [0.00,0.00] | 0.01 [0.00,0.03] | 0.17 [0.08,0.27] | 0.01 [0.00,0.03] | 0.01 [0.00,0.03] | 0.09 [0.04,0.16] |
| lever:8 | -0.62 | -0.01 | 0.43 [0.22,0.66] | 0.49 [0.32,0.65] | 0.23 [0.11,0.36] | 0.52 [0.30,0.74] | 0.03 [0.00,0.06] | 0.01 [0.00,0.03] | 0.59 [0.41,0.75] |
| lever:16 | -0.87 | -0.04 | 0.54 [0.32,0.75] | 0.76 [0.62,0.89] | 0.46 [0.26,0.66] | 0.60 [0.36,0.79] | 0.02 [0.00,0.05] | 0.02 [0.00,0.05] | 0.76 [0.62,0.89] |
| offset:4 | -0.27 | -0.00 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:8 | -0.72 | -0.01 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| offset:16 | -0.88 | -0.03 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] |
| qscale:0.1 | -0.80 | -0.88 | 0.07 [0.01,0.15] | 0.01 [0.00,0.03] | 0.03 [0.00,0.08] | 0.15 [0.08,0.23] | 0.03 [0.00,0.08] | 1.00 [1.00,1.00] | 1.00 [1.00,1.00] |
| qscale:0.3 | -0.52 | -0.66 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.03 [0.00,0.08] | 0.68 [0.64,0.72] | 0.06 [0.00,0.15] |
| rscale:1.5 | -0.12 | -0.06 | 0.95 [0.91,0.98] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.05 [0.00,0.11] | 0.05 [0.00,0.12] | 0.04 [0.00,0.09] |
| rscale:2.5 | -0.42 | -0.22 | 1.00 [1.00,1.00] | 0.28 [0.24,0.33] | 0 [0.00,0.00] | 0.01 [0.00,0.03] | 0.16 [0.04,0.28] | 0.14 [0.03,0.26] | 0.19 [0.12,0.25] |
| rscale:4 | -0.65 | -0.44 | 1.00 [1.00,1.00] | 0.64 [0.57,0.72] | 0 [0.00,0.00] | 0.12 [0.08,0.15] | 0.20 [0.08,0.33] | 0.19 [0.08,0.31] | 0.52 [0.44,0.60] |
| biasdrift:3 | -0.10 | -0.24 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.02 [0.00,0.05] | 0 [0.00,0.00] | 0.01 [0.00,0.03] |
| biasdrift:6 | -0.34 | -0.62 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.03 [0.00,0.08] | 0.03 [0.00,0.08] | 0.02 [0.00,0.05] |
| biasdrift:16 | -0.77 | -0.87 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 1.00 [1.00,1.00] | 0.99 [0.97,1.00] | 0.08 [0.01,0.17] |
| gap:2 | -0.16 | -0.25 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.06 [0.01,0.13] | 0.04 [0.00,0.10] | 0.01 [0.00,0.03] |
| gap:4 | -0.31 | -0.42 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.09 [0.02,0.17] | 0.10 [0.03,0.19] | 0.05 [0.00,0.12] |
| transpose:1 | -0.08 | -0.10 | 0.02 [0.00,0.05] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.17 [0.06,0.28] | 0.16 [0.05,0.28] | 0.15 [0.04,0.27] |
| yaw90:1 | -0.12 | -0.15 | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0 [0.00,0.00] | 0.18 [0.05,0.32] | 0.22 [0.08,0.38] | 0.17 [0.03,0.33] |

## 2. The cells the reviewer question is about

Best single detector, two-sided pooled threshold / within-donor threshold / one-sided up (pooled).

| cell | d10 | d30 | best detector (pooled two-sided) | power [CI] | best within-donor | max over detectors, one-sided up | any of (b)-(f), Bonferroni |
|---|---|---|---|---|---|---|---|
| delay:0.1 | -0.01 | +0.00 | bias_drift | 0.02 [0.00,0.05] | bias_chi2 0.02 | bias_drift 0.03 | 0.01 |
| delay:0.2 | -0.04 | -0.02 | bias_drift | 0.05 [0.00,0.11] | bias_drift 0.02 | bias_drift 0.03 | 0.02 |
| delay:0.3 | -0.08 | -0.06 | bias_drift | 0.06 [0.00,0.13] | bias_chi2 0.04 | bias_drift 0.04 | 0.03 |
| delay:0.5 | -0.18 | -0.15 | bias_drift | 0.08 [0.00,0.19] | bias_chi2 0.06 | bias_chi2 0.15 | 0.06 |
| offset:0.5 | -0.02 | -0.00 | nis_mean | 0 [0.00,0.00] | nis_mean 0 | nis_mean 0 | 0 |
| offset:1 | -0.03 | -0.00 | nis_mean | 0 [0.00,0.00] | nis_mean 0 | nis_mean 0 | 0 |
| offset:2 | -0.09 | -0.00 | nis_mean | 0 [0.00,0.00] | nis_mean 0 | nis_mean 0 | 0 |
| offset:4 | -0.27 | -0.00 | nis_mean | 0 [0.00,0.00] | nis_mean 0 | nis_mean 0 | 0 |
| offset:8 | -0.72 | -0.01 | nis_mean | 0 [0.00,0.00] | nis_mean 0 | nis_mean 0 | 0 |
| offset:16 | -0.88 | -0.03 | nis_mean | 0 [0.00,0.00] | nis_mean 0 | nis_mean 0 | 0 |
| qscale:0.1 | -0.80 | -0.88 | bias_chi2 | 1.00 [1.00,1.00] | bias_chi2 0.95 | bias_chi2 1.00 | 1.00 |
| qscale:0.3 | -0.52 | -0.66 | bias_chi2 | 0.68 [0.64,0.72] | bias_chi2 0.42 | bias_chi2 0.99 | 0.06 |
| biasdrift:1 | -0.01 | -0.04 | bias_drift | 0.01 [0.00,0.03] | bias_chi2 0.01 | bias_chi2 0.01 | 0 |
| biasdrift:3 | -0.10 | -0.24 | bias_drift | 0.02 [0.00,0.05] | bias_drift 0.01 | bias_drift 0.03 | 0.01 |
| biasdrift:6 | -0.34 | -0.62 | bias_drift | 0.03 [0.00,0.08] | bias_drift 0.02 | bias_chi2 0.96 | 0.02 |
| biasdrift:16 | -0.77 | -0.87 | bias_drift | 1.00 [1.00,1.00] | bias_chi2 0.75 | bias_chi2 1.00 | 0.08 |
| gap:0.5 | -0.03 | -0.02 | bias_chi2 | 0.02 [0.00,0.05] | bias_chi2 0.02 | bias_drift 0.01 | 0.01 |
| gap:1 | -0.06 | -0.08 | bias_drift | 0.03 [0.00,0.07] | bias_drift 0.03 | bias_drift 0.02 | 0.03 |
| gap:2 | -0.16 | -0.25 | bias_drift | 0.06 [0.01,0.13] | bias_drift 0.02 | bias_chi2 0.07 | 0.01 |
| gap:4 | -0.31 | -0.42 | bias_chi2 | 0.10 [0.03,0.19] | bias_chi2 0.07 | bias_drift 0.21 | 0.05 |
| transpose:1 | -0.08 | -0.10 | bias_drift | 0.17 [0.06,0.28] | bias_chi2 0.16 | bias_chi2 0.25 | 0.15 |
| yaw90:1 | -0.12 | -0.15 | bias_chi2 | 0.22 [0.08,0.38] | bias_chi2 0.19 | bias_drift 0.32 | 0.17 |

## 3. All cells: paired two-sided power, pooled threshold (CI in tables/power_all.csv)

| cell | d10 | d30 | nis_mean | w30max | ac1 | lb10 | bias_drift | bias_chi2 | any5 (Bonf.) |
|---|---|---|---|---|---|---|---|---|---|
| delay:0.1 | -0.01 | +0.00 | 0 | 0 | 0 | 0 | 0.02 | 0.02 | 0.01 |
| delay:0.2 | -0.04 | -0.02 | 0 | 0 | 0 | 0 | 0.05 | 0.02 | 0.02 |
| delay:0.3 | -0.08 | -0.06 | 0 | 0 | 0 | 0 | 0.06 | 0.04 | 0.03 |
| delay:0.5 | -0.18 | -0.15 | 0 | 0 | 0 | 0 | 0.08 | 0.06 | 0.06 |
| lever:0.5 | +0.00 | -0.00 | 0 | 0 | 0 | 0 | 0.01 | 0.01 | 0 |
| lever:1 | -0.01 | -0.00 | 0 | 0 | 0 | 0 | 0.01 | 0 | 0 |
| lever:2 | -0.03 | +0.00 | 0 | 0 | 0 | 0 | 0.01 | 0.01 | 0.01 |
| lever:4 | -0.17 | -0.00 | 0.01 | 0 | 0.01 | 0.17 | 0.01 | 0.01 | 0.09 |
| lever:8 | -0.62 | -0.01 | 0.43 | 0.49 | 0.23 | 0.52 | 0.03 | 0.01 | 0.59 |
| lever:16 | -0.87 | -0.04 | 0.54 | 0.76 | 0.46 | 0.60 | 0.02 | 0.02 | 0.76 |
| offset:0.5 | -0.02 | -0.00 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:1 | -0.03 | -0.00 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:2 | -0.09 | -0.00 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:4 | -0.27 | -0.00 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:8 | -0.72 | -0.01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:16 | -0.88 | -0.03 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| colorR:5 | -0.03 | -0.00 | 0.35 | 0.05 | 0.20 | 0.12 | 0.04 | 0.01 | 0.13 |
| colorR:15 | -0.05 | -0.01 | 0.31 | 0.08 | 0.28 | 0.21 | 0.02 | 0.01 | 0.18 |
| colorR:45 | -0.08 | -0.01 | 0.13 | 0.08 | 0.07 | 0.30 | 0.02 | 0.02 | 0.22 |
| colorR:120 | -0.09 | -0.01 | 0.12 | 0.06 | 0.02 | 0.09 | 0.01 | 0.02 | 0.11 |
| qscale:0.1 | -0.80 | -0.88 | 0.07 | 0.01 | 0.03 | 0.15 | 0.03 | 1.00 | 1.00 |
| qscale:0.3 | -0.52 | -0.66 | 0 | 0 | 0 | 0 | 0.03 | 0.68 | 0.06 |
| qscale:3 | +0.10 | +0.07 | 0 | 0 | 0 | 0 | 0.06 | 0.02 | 0.01 |
| qscale:10 | +0.11 | +0.08 | 0 | 0 | 0 | 0 | 0.08 | 0.03 | 0.02 |
| rscale:0.5 | +0.07 | +0.03 | 0.44 | 0 | 0 | 0 | 0.03 | 0.01 | 0.01 |
| rscale:1.5 | -0.12 | -0.06 | 0.95 | 0 | 0 | 0 | 0.05 | 0.05 | 0.04 |
| rscale:2.5 | -0.42 | -0.22 | 1.00 | 0.28 | 0 | 0.01 | 0.16 | 0.14 | 0.19 |
| rscale:4 | -0.65 | -0.44 | 1.00 | 0.64 | 0 | 0.12 | 0.20 | 0.19 | 0.52 |
| biasdrift:1 | -0.01 | -0.04 | 0 | 0 | 0 | 0 | 0.01 | 0.01 | 0 |
| biasdrift:3 | -0.10 | -0.24 | 0 | 0 | 0 | 0 | 0.02 | 0 | 0.01 |
| biasdrift:6 | -0.34 | -0.62 | 0 | 0 | 0 | 0 | 0.03 | 0.03 | 0.02 |
| biasdrift:16 | -0.77 | -0.87 | 0 | 0 | 0 | 0 | 1.00 | 0.99 | 0.08 |
| gap:0.5 | -0.03 | -0.02 | 0 | 0 | 0 | 0 | 0.01 | 0.02 | 0.01 |
| gap:1 | -0.06 | -0.08 | 0 | 0 | 0 | 0 | 0.03 | 0.03 | 0.03 |
| gap:2 | -0.16 | -0.25 | 0 | 0 | 0 | 0 | 0.06 | 0.04 | 0.01 |
| gap:4 | -0.31 | -0.42 | 0 | 0 | 0 | 0 | 0.09 | 0.10 | 0.05 |
| transpose:1 | -0.08 | -0.10 | 0.02 | 0 | 0 | 0 | 0.17 | 0.16 | 0.15 |
| yaw90:1 | -0.12 | -0.15 | 0 | 0 | 0 | 0 | 0.18 | 0.22 | 0.17 |

## 4. Sensitivity: within-donor thresholds, paired two-sided power

| cell | nis_mean | w30max | ac1 | lb10 | bias_drift | bias_chi2 | any5 (uncorrected) |
|---|---|---|---|---|---|---|---|
| delay:0.1 | 0 | 0 | 0 | 0 | 0.01 | 0.02 | 0.02 |
| delay:0.2 | 0 | 0 | 0 | 0 | 0.02 | 0.02 | 0.03 |
| delay:0.3 | 0 | 0 | 0 | 0 | 0.03 | 0.04 | 0.05 |
| delay:0.5 | 0 | 0 | 0 | 0 | 0.05 | 0.06 | 0.07 |
| lever:0.5 | 0 | 0 | 0 | 0 | 0 | 0.01 | 0.01 |
| lever:1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| lever:2 | 0 | 0.02 | 0.03 | 0.06 | 0 | 0 | 0.08 |
| lever:4 | 0.45 | 0.24 | 0.39 | 0.62 | 0 | 0 | 0.64 |
| lever:8 | 0.70 | 0.67 | 0.60 | 0.74 | 0.01 | 0 | 0.85 |
| lever:16 | 0.90 | 0.84 | 0.77 | 0.86 | 0.02 | 0 | 0.94 |
| offset:0.5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| offset:16 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| colorR:5 | 0.56 | 0.12 | 0.95 | 0.27 | 0.01 | 0 | 0.97 |
| colorR:15 | 0.38 | 0.13 | 0.90 | 0.96 | 0 | 0.01 | 0.97 |
| colorR:45 | 0.34 | 0.12 | 0.78 | 0.93 | 0.01 | 0.01 | 0.97 |
| colorR:120 | 0.45 | 0.07 | 0.54 | 0.77 | 0 | 0.01 | 0.81 |
| qscale:0.1 | 0.16 | 0.08 | 0.29 | 0.64 | 0.02 | 0.95 | 0.99 |
| qscale:0.3 | 0.01 | 0.01 | 0 | 0 | 0.02 | 0.42 | 0.43 |
| qscale:3 | 0 | 0 | 0 | 0 | 0.01 | 0.01 | 0.02 |
| qscale:10 | 0 | 0 | 0.01 | 0 | 0.07 | 0.02 | 0.08 |
| rscale:0.5 | 0.99 | 0.33 | 0.04 | 0 | 0.02 | 0.01 | 0.37 |
| rscale:1.5 | 1.00 | 0.51 | 0 | 0 | 0.02 | 0.05 | 0.54 |
| rscale:2.5 | 1.00 | 0.86 | 0 | 0.08 | 0.12 | 0.12 | 0.93 |
| rscale:4 | 1.00 | 0.91 | 0.40 | 0.45 | 0.11 | 0.17 | 1.00 |
| biasdrift:1 | 0 | 0 | 0 | 0 | 0 | 0.01 | 0.01 |
| biasdrift:3 | 0 | 0 | 0 | 0 | 0.01 | 0 | 0.01 |
| biasdrift:6 | 0 | 0 | 0 | 0 | 0.02 | 0.02 | 0.03 |
| biasdrift:16 | 0 | 0 | 0 | 0 | 0.75 | 0.75 | 0.75 |
| gap:0.5 | 0 | 0 | 0 | 0 | 0.01 | 0.02 | 0.02 |
| gap:1 | 0 | 0 | 0 | 0 | 0.03 | 0.03 | 0.04 |
| gap:2 | 0 | 0 | 0 | 0 | 0.02 | 0.02 | 0.03 |
| gap:4 | 0 | 0 | 0 | 0 | 0.06 | 0.07 | 0.11 |
| transpose:1 | 0.07 | 0.02 | 0.04 | 0 | 0.13 | 0.16 | 0.16 |
| yaw90:1 | 0 | 0 | 0 | 0 | 0.12 | 0.19 | 0.23 |

## 4b. Threshold stability: the 9-baseline-seed set of the reduced c2_supp item 2 vs the 12 seeds used here (pooled, two-sided)

Two-sided half-width, window init / bias: nis_mean: 0.864 vs 0.87 / 0.865 vs 0.865; w30max: 10.2 vs 9.65 / 10.2 vs 9.72; ac1: 0.235 vs 0.241 / 0.232 vs 0.241; lb10: 1.22e+03 vs 1.26e+03 / 1.09e+03 vs 1.17e+03; bias_drift: 55.1 vs 53.6 / 34.1 vs 37.2; bias_chi2: 1.42e+03 vs 601 / 1.43e+03 vs 613

| cell | detector | power with 12-seed threshold | power with 9-seed threshold |
|---|---|---|---|
| qscale:0.3 | bias_chi2 | 0.68 | 0.05 |
| biasdrift:16 | bias_chi2 | 0.99 | 0.54 |
| rscale:4 | w30max | 0.64 | 0.57 |

(inference) bias_chi2 and bias_drift are heavy-tailed across runs (a few drives/seeds give chi2 in the thousands), so their pooled 97.5 % quantile moves a lot with the seed set; the shift caused by qscale:0.3 is a steady 7-8x baseline on 15 of 17 drives. The qscale:0.3 'detection' by bias_chi2 is therefore threshold-fragile and should be quoted together with the 9-seed result and the within-donor value.


## 5. Check: detector (a) vs C2 formal report_auto §3 (paired NIS two-sided power)

Cell-level: 4080 cells compared (new run vs stored formal stats), max |NIS-mean difference| = 1.55e-08; cells without a formal counterpart: 0.
Power-level: 38 cells; power from this run vs power recomputed from the formal jsonl (c2_analysis) vs the number printed in report_auto §3 (2 decimals). Differences > 0.02: 0.


max |this run - formal recomputed| over cells = 0.0000; max |this run - printed| = 0.0037.

## Compute

Local CPU only (no Kaggle): 204 world-jobs (102 with all 39 cells, 102 baseline-only), 4 workers, wall 4600 s (about 77 min), 5.0 core-hours of filter runs (no forks). Pre-run estimate 3.4-5.4 core-hours (about 1 h wall at 4 workers), below the 4 h threshold for Kaggle, so no kernel was built. Per-cell cost was about 3 core-s without forks, so the 10-20x scaling of the reduced run (which included fork runs) did not apply.

## Reading

Question: does any detector see delay, gap, qscale:0.3 or biasdrift k=3/6?

- delay (all levels), gap (all levels), offset (all levels): no. Best single detector over all six reaches 0.10 (delay/gap, any level), offset exactly 0; within-donor thresholds do not raise it; the best one-sided-up value is 0.21 (section 2). The Bonferroni union is 0.06 at most.
- biasdrift k=3 / k=6: no (best detector 0.02 / 0.03); only k=16 is visible, to the bias-estimate change (e) 1.00 and to bias+P chi2 (f) 0.99 (the latter drops to 0.54 with the 9-seed threshold; (e) is stable). Mean NIS, window max, autocorrelation and Ljung-Box are 0 for every biasdrift level.
- qscale:0.3: NO for the innovation-based detectors (a)-(e) (<= 0.03); the bias+P chi2 (f) reaches 0.68 at the 12-seed pooled threshold (within-donor 0.42, 9-seed threshold 0.05, section 4b), i.e. the one case where a non-NIS detector sees a Q-scale error, and fragile. qscale:0.1 is seen by (f) at 1.00.
- Where non-NIS detectors do add: lever (window max (b) 0.76 vs NIS 0.54 at 16 m; Ljung-Box (d) 0.17 at 4 m where NIS is 0.01), and rscale (NIS is already ~1). transpose / yaw90: at most 0.17 / 0.22.
- offset and lever <= 2 m, delay, gap: undetectable by every detector tried; these remain 'absorbed' errors in the sense of the paper. The 'straw man' objection is therefore answered for these classes: five further statistics, a within-donor threshold and one-sided variants do not recover them. (inference) The reason is structural, not a power problem: these faults leave the innovation sequence statistically unchanged (delay, gap, offset) or move the bias estimate within what Q allows (biasdrift k<=6).

Caveats: post hoc; thresholds are seed-pair (conservative, power is a lower bound); detectors (b)-(f) and the Ljung-Box lag are my choices made after seeing C2; the bias+P chi2 and bias-change statistics use the filter's internal bias states, which a deployed monitor may not export; 6 fault seeds per drive, drive-cluster CIs over 17 drives.
