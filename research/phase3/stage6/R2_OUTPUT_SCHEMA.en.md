# R2 simulation-side output format description (for the analysis side; written before the implementation; if the implementation deviates, this file is updated and the deviation is recorded in the "Change log" at the end of the file)

> English translation of `R2_OUTPUT_SCHEMA.md`. The original is a frozen file (its SHA-256 is in the freeze manifest in this directory) and is kept unchanged; this translation is not part of the freeze. Run 1, 2 and 3 (R1, R2, R3) are Experiments 1, 2 and 3 of the article. Where the two differ, the original is authoritative.

Scope: the output directory produced by `scripts/r2_run.py` (the formal run is `runs/r2_formal_20261128/`; the smoke run is `runs/r2_smoke/`). Basis: `R2_DESIGN.md` §2.4, §8, §10.
This document is the contract between the simulation side and the analysis side. Field names, dtype, shape, units and key names follow this document.

---

## 1. Directory structure

```
<out>/
  worlds/
    <drive>_s<seed>.jsonl          all cells of one world, one cell per line (JSON)
    <drive>_s<seed>.forks.npz      all fork arrays of one world (compressed npz)
    <drive>_s<seed>.series.npz     all per-epoch series of one world (compressed npz)
    <drive>_s<seed>.done           world-complete marker (JSON; written last; contains the digests of the three files)
  errors/<drive>_s<seed>.txt       exception stack of a failed world (a failed world produces no file under worlds/; if the same world is later re-run successfully, this file is deleted)
  lock_<i>_<N>                     lock file of a running shard (process id, start time); deleted on normal exit; ignored by the analysis side
  run_config_<mode>.json           the seed list recorded when that mode (formal / baseline) was first started; ignored by the analysis side
  env.txt                          versions, number of CPUs, manifest sha256, start time (created when the first shard starts; there is no git commit, see the change log)
  log_*.txt                        standard output of each shard (shell redirection)
  (later produced by the analysis side: merged/, R2_OUTPUT_MANIFEST.json, report_r2.md, result_r2.json)
```

- `<drive>` is a name from `c2.list_drives()` (e.g. `2020-05-14-US-MTV-1`), and `<seed>` is a decimal integer (e.g. `3003`). Example file name: `2020-05-14-US-MTV-1_s3003.jsonl`.
- **One world = (drive, seed).** A world either has all four files (`.done` exists) or has only `.tmp` (a leftover file that is redone when resuming; the analysis side reads only worlds that have `.done`, and must not read `.tmp`).
- The world group is determined by the seed (constants at the top of `r2.py`):
  - Fault worlds: seeds 3003 to 3008 (17 drives × 6 = 102 worlds, **100 cells** each);
  - Calibration group: seeds 3009 to 3024 (17 × 16 = 272 worlds, **6 cells** each);
  - Check group: seeds 3025 to 3040 (272 worlds, **6 cells** each);
  - Smoke: seed 5001 (not part of any analysis).
- The `mode` field of a world's jsonl: `"formal"` (fault worlds), `"baseline"` (calibration and check groups), `"smoke"`.

## 2. List of cells (`(label, setting)`)

`label` is the fault level: `base` (no fault) or `<cls>:<val>`, with `val` in `%g` format (`c2.fault`): e.g. `delay:0.5`, `lever:16`, `qscale:0.1`, `qscale:3`, `rscale:4`, `biasdrift:16`, `gap:4`, `transpose:1`, `yaw90:1`, `delay:0.001`, `biasdrift_late:16`.
`setting` is the R setting and the gate setting: `cal` (rv=1.0), `cons` (rv=4.0), `rstar` (rv tuned in every run so that the mean NIS ≈ 2), `rfix` (rv=0.55, new in R2); the suffix `_ng` = innovation gate off (`cal_ng`, `rstar_ng`). rv is a multiplier of the variance, applied equally to position and velocity.

**Baseline-only worlds (calibration group, check group)**: 1 label × 6 settings = 6 cells:
`base@cal`, `base@cons`, `base@rstar`, `base@cal_ng`, `base@rstar_ng`, `base@rfix`.

**Fault worlds**: 39 + 3 labels, 100 cells (= the 85 cells of run 1 + 15 new cells). The complete list (produced by `r2.plan_r2()`; the order is the row order of the jsonl):

| label | setting (new cells are marked in **bold**) |
|---|---|
| base | cal, cons, rstar, cal_ng, rstar_ng, **rfix** |
| delay:0.1, delay:0.2 | cal |
| delay:0.3 | cal, rstar |
| delay:0.5 | cal, rstar, cons, **rfix** |
| lever:0.5, 1, 2, 4 | cal, cal_ng |
| lever:8 | cal, rstar, cal_ng, rstar_ng |
| lever:16 | cal, rstar, cons, cal_ng, rstar_ng |
| offset:0.5, 1, 2, 4 | cal |
| offset:8 | cal, rstar |
| offset:16 | cal, rstar, cons |
| colorR:5, 15 | cal |
| colorR:45 | cal, rstar |
| colorR:120 | cal, rstar, cons |
| qscale:0.1, qscale:0.3 | cal, **cons, rstar, rfix** |
| qscale:3 | cal, rstar |
| qscale:10 | cal, rstar, cons |
| rscale:0.5, 1.5 | cal, cal_ng |
| rscale:2.5 | cal, rstar, cal_ng, rstar_ng |
| rscale:4 | cal, rstar, cons, cal_ng, rstar_ng |
| biasdrift:1, 3 | cal |
| biasdrift:6, biasdrift:16 | cal, rstar (k=16 also has cons), **rfix** (both have it) |
| gap:0.5, 1 | cal |
| gap:2 | cal, rstar, **rfix** |
| gap:4 | cal, rstar, cons, **rfix** |
| transpose:1, yaw90:1 | cal, rstar, cons |
| **delay:0.001** | **cal** (no forks, see §3) |
| **biasdrift_late:6, biasdrift_late:16** | **cal** |

(The settings of bias k=6 are cal, rstar, rfix; those of bias k=16 are cal, rstar, cons, rfix.)

- If the `prepare` of a fault cell fails (initialization finds no alignment, `"failed" in init`), the jsonl has only **one line** for that label: `{drive, seed, cls, val, label, setting: "all", init: {...}, failed: true}`, with no stats and no fork/series keys; `mode` and `phone` are added as usual. The 102 worlds of run 1 had no such case.
- A cell whose initialization did not pass the gate (`init.accepted == false`) but did not fail is still run and stored as usual; A3 (analyze only the worlds whose baseline passes the gate) is judged by the analysis side, using `init.accepted` of `base@cal` (the same method as `c2_analysis.py:128-135`).

## 3. `<drive>_s<seed>.jsonl`

Each line is one JSON object (Python `json.dumps`, `NaN` and `Infinity` allowed; reading with Python `json.loads` is enough). Fields = the fields of run 1's `c2.cell_record` (`c2.py:424-437`) plus the new fields. **The content is fully determined by (drive, seed, code version), with no timestamp or elapsed-time field** (elapsed time is in `.done`).

Fields carried over from run 1 (definitions the same as in run 1):

| Field | Type | Description |
|---|---|---|
| `drive`, `seed` | str, int | |
| `noise` | str | always `"boot"` |
| `t_off` | float | window start (s), taken from `runs/c2_supp_20261030/toff.json` (fixed value; 300.0 or 0.0) |
| `cls`, `val`, `label` | str, float/null, str | `cls` is one of `none`, `delay`, `lever`, `offset`, `colorR`, `qscale`, `rscale`, `biasdrift`, `gap`, `transpose`, `yaw90`, `biasdrift_late`; `val` of a baseline is null |
| `setting` | str | see §2 |
| `rv` | float | the R variance multiplier of that cell's filter (the tuned value for rstar) |
| `donor` | str | donor date (`YYYY-MM-DD`) |
| `gate` | bool | whether the innovation gate is on |
| `init` | dict | `accepted`(bool), `psi`, `sd_deg`, `t_start`(s, relative to `tt[0]`), `branch`, `static_ok`, `ks`, `nmov`, `yaw_err0`(deg) |
| `stats` | dict | `n_upd`, `nis_mean`, `nis_med`, `along_mean`, `corr_nis_speed`, `n_rej`; statistics window = the updates that were accepted (`status=1`) with `t ≥ t_stat0` (that is, the `init` window) |
| `stats_win` | dict | `{"init": {same as stats}, "bias": {n_upd, nis_mean, nis_med, along_mean, corr_nis_speed}}`. The `bias` window = `t ≥ t_eff0`. **For the `biasdrift` classes (k=1,3,6,16), `t_eff0` = `tr.t0 + 360 s` (same as run 1); for the `biasdrift_late` classes, `t_eff0` = `max(t_stat0, tr.t0 + 860 s)` (monitoring segment); for the other classes, `t_eff0 = max(t_stat0, tr.t0 + 360 s)`, whose content is the same as or slightly shorter than the `init` window, and is not used** |
| `nfork`, `nfork_eff` | int | number of forks; number of forks with `in_eff = 1` |
| `cov`, `cov_eff` | dict | keys `"1","2","5","10","20","30","45","60"` (JSON converts integer keys to strings); values are the coverage (0 to 1) or NaN |
| `unhealed_rate`, `yaw_fork_med`, `e0_med` | float | same as run 1 |
| `rstar_conv`, `rstar_nev`, `rstar_nis_tuned` | bool, int, float | **only in cells whose `setting` is `rstar` or `rstar_ng`** |

New fields:

| Field | Type | Description |
|---|---|---|
| `world` | str | `"<drive>_s<seed>"`, equal to the file stem |
| `mode` | str | `"formal"` / `"baseline"` / `"smoke"` |
| `phone` | str | the phone used by that drive (`c2.pick_phone`) |
| `fork_key`, `fork_file` | str | the key of the fork array inside `fork_file` (a file name, located in `worlds/`); **`delay:0.001@cal` does not have these two fields (no forks are made)**, all other successful cells have them |
| `series_key`, `series_file` | str | the key prefix of the series inside `series_file` (see §5); all successful cells have them |
| `n_epoch` | int | length of the series (the number of GNSS update epochs within that run, including those skipped by the gate and those force-accepted); equal to the length of `series_key:t` |
| `t_stat0` | float | start of the statistics window, filter absolute time (s; `tt[kb] + 120`) |
| `t_eff0` | float | start of the `bias` window (see above), filter absolute time |
| `t_tr0` | float | trajectory start `tr["t0"]` (filter absolute time, s). The onset time of `biasdrift` / `biasdrift_late` is `t_tr0 + 300 s` / `t_tr0 + 800 s`, ramping in over 60 s; the reference segment of X1 = the accepted updates with `t_stat0 ≤ t < t_tr0 + 800`, the monitoring segment = `t ≥ t_tr0 + 860` |
| `n_epoch_acc` | int | number of updates in the series with `status ∈ {1, 2}` (= the number of position updates actually executed by the filter) |
| `trRp_EN` | float | the sum of the east and north diagonal entries of the position measurement-noise covariance actually used in that cell, `Rp[0,0] + Rp[1,1]` (float64; **rv already multiplied in**; = rv × the east-north variance sum of the R table, where the sum of the R table is about 3.3802 m², not the rounded 3.381). The denominator of `rho`. |
| `rho` | dict | `{"init": float, "bias": float}` (NaN when there is no update). **ρ at simulation time** (used in design §5.8 point 2): for each accepted (`status = 1`) position update in the window, ρ_k is taken **before the update** = tr(H P Hᵀ)_EN ÷ tr(R_p)_EN = (P[0,0] + P[1,1]) ÷ (R_p[0,0] + R_p[1,1]) = ÷ `trRp_EN`, where P is the filter covariance before the position update (in memory, float64, before conversion to float32) and **R_p is already multiplied by the rv of that cell** (R_p = rv × R_cal; denominator = the `trRp_EN` of that cell); `init` = the **median** of ρ_k over these updates with `t ≥ t_stat0`, `bias` = the median over these updates with `t ≥ t_eff0` (`t_stat0`, `t_eff0` see below). The definition is the same as `c5_b1.LogEKF` (the only difference: LogEKF takes all executed updates and cuts the warm-up by the number of updates; here the same set of accepted updates as in the NIS statistics is used). Recomputed from the series: ρ_k = (S_EE + S_NN − `trRp_EN`) ÷ `trRp_EN` (**use the `trRp_EN` of that cell's jsonl, not any hard-coded constant**), then take the median over `status == 1 & t ≥ t0`; it agrees with `rho` to 1e-5 (float32 series; 1e-9 for float64) |

`fork_key` = `series_key` = `"<label>@<setting>"` (e.g. `bias:16@cal`, `base@rstar_ng`).

## 4. `<drive>_s<seed>.forks.npz`

- Key `cols`: a `<U` string array of **41 column names** (the column order of the fork array):
  the original 32 columns of `c2.FORK_COLS`, order unchanged: `t, e0, yaw_err, spd, dgap, in_eff, nrej_cum, nupd_cum, err1, err2, err5, err10, err20, err30, err45, err60, nees1, …, nees60, cov1, …, cov60`;
  plus `t_abs`, `trP1, trP2, trP5, trP10, trP20, trP30, trP45, trP60` (9 columns in all).
- Each cell with forks has one key `<label>@<setting>` (= the `fork_key` of the jsonl), and the value is **float64, shape (nfork, 41)** (nfork is the number of forks of that cell, about 16 to 23; it may be 0, in which case the shape is (0, 41)).
- Meaning and units of the columns:
  - `t`: the fork time, in seconds relative to `tt[0]` (the start of the filter time axis); `t_abs`: the filter absolute time of the fork (seconds, about 1.6e9), = `tt[k]` at that time. **Always use `t_abs` as the pairing key** (two cells of the same world are matched by the nearest neighbor of `t_abs` with |Δ| < 0.002 s; `t` of the delay classes cannot be used because `tt[0]` is shifted).
  - `e0`: horizontal position error at the fork instant (m); `yaw_err`: yaw error (deg); `spd`: true speed (m/s); `dgap`: time since the end of the most recent gap (s; NaN if there is no gap); `in_eff`: whether the fork is inside the window (0/1; for the window see the rules for `t_stat0` and `t_eff0` in §3: `biasdrift` and `biasdrift_late` use `t_eff0`, the other classes use `t_stat0`); `nrej_cum`, `nupd_cum`: cumulative number of skipped / executed position updates.
  - `err{T}`: horizontal position error after an outage of T seconds (m); `nees{T}`: NEES at the same time (dimensionless, using `g.P[0:2,0:2]`); `cov{T}`: 1.0 if `nees{T} ≤ χ²₂(0.95)`, otherwise 0.0; NaN if there is no record for that T. T ∈ {1,2,5,10,20,30,45,60}.
  - `trP{T}`: the east-north trace of the position covariance after an outage of T seconds, `P[0,0] + P[1,1]` (m²).
- Fork conditions (carried over from run 1): one every 60 s, skipped if the true speed is < 3 m/s, warm-up 120 s, outage 60 s.

## 5. `<drive>_s<seed>.series.npz`

- Key `cols`: a `<U` string array of 32 column names (the column order of `x`, see below).
- Each successful cell has four keys (`<key>` = the `series_key` of the jsonl = `<label>@<setting>`; the key names contain `:` and `@` and are used directly as strings):

| Key | dtype | shape | Description |
|---|---|---|---|
| `<key>:t` | float64 | (n,) | filter time (s, epoch seconds, about 1.6e9), one per GNSS update epoch (the `t` of `c2.py:334`); increasing |
| `<key>:ci` | int32 | (n,) | the index of that GNSS epoch on the world's GNSS time axis `w.Tc`. **The pairing key per epoch**: the same GNSS epoch in different cells of the same world has the same `ci` (different cells may start at different points; align with `ci`, not with `t`) |
| `<key>:s` | int8 | (n,) | `status`: 0 = the position update was skipped by the innovation gate; 1 = accepted (`nis_pos ≤ 18.42` or gate off); 2 = force-accepted after 5 consecutive skips. **The updates that enter the statistics (`stats` / `stats_win`) = `status == 1` and `t ≥ t_stat0` (init window) or `t ≥ t_eff0` (bias window)**; `status == 2` and 0 do not enter |
| `<key>:x` | float32 | (n, 32) | per-epoch quantities, column order = `cols` |

`n` = the `n_epoch` of the jsonl, about 1,000 to 1,300 (every GNSS epoch after the filter starts is recorded, **including the warm-up period with `t < t_stat0`** and the skipped ones). About 141 B × n per run.

The 32 columns of `x` (fixed order; units):

| # | Column | Unit | Definition (epoch k) |
|---|---|---|---|
| 0 | `nis_pos` | – | position NIS (east-north, 2 dimensions): `z[:2]ᵀ S2⁻¹ z[:2]`, `z = Pc − f.p` (before the update), `S2 = (Hp P Hpᵀ + Rp)[:2,:2]` |
| 1 | `nis_vel` | – | velocity NIS (2 dimensions): **after** the position update, before the velocity update: `zv = Vm − f.v[:2]`, `Sv = Hv P⁺ Hvᵀ + Rv`. When the position update is skipped (`s = 0`), P⁺ = P |
| 2–4 | `nu_E, nu_N, nu_U` | m | position innovation vector `z` (before the update) |
| 5–8 | `S_EE, S_NN, S_EN, S_UU` | m² | elements of the position innovation covariance S (before the update). `trS_EN = S_EE + S_NN`; `trHPHt_EN = S_EE + S_NN − trRp_EN` (`trRp_EN` = rv × tr(R_cal,EN), in that cell's jsonl record, about rv × 3.3802 m²) |
| 9–10 | `nuv_E, nuv_N` | m/s | velocity innovation vector `zv` (after the position update, before the velocity update) |
| 11–13 | `Sv_EE, Sv_NN, Sv_EN` | (m/s)² | elements of the velocity innovation covariance `Sv` |
| 14–16 | `rpos_E, rpos_N, rpos_U` | m | position residual `Pc − f.p` **after both updates have been done**; NaN when `s = 0` |
| 17–18 | `rvel_E, rvel_N` | m/s | velocity residual `Vm − f.v[:2]` after both updates have been done |
| 19–20 | `ep_E, ep_N` | m | predicted position error before the update: `f.p[:2] − w.pc[ci, :2]` (prediction minus truth; the truth is the IMU point trajectory) |
| 21–22 | `shift_E, shift_N` | m | deterministic shift of the measurement relative to the truth: for the lever arm, the rotated `(cs·lx − sn·ly, sn·lx + cs·ly)` (`cs, sn = cos, sin(th_c[ci])`); for the offset, the constant `(0.7071·v, 0.7071·v)`; 0 for the other faults |
| 23–24 | `vf_E, vf_N` | m/s | the filter velocity `f.v[:2]` before the update |
| 25–27 | `ba_x, ba_y, ba_z` | m/s² | the accelerometer bias estimate `f.ba` before the update |
| 28–30 | `bg_x, bg_y, bg_z` | rad/s | the gyro bias estimate `f.bg` before the update |
| 31 | `chib` | – | bias χ²: `baᵀ P_ba⁻¹ ba + bgᵀ P_bg⁻¹ bg` (before the update; the same as `c2_supp_lib.run_filter_ex`) |

Identity (usable by the analysis side): `nu_{E,N} = n − e`, `e = ep − shift`, `n` = the measurement noise (including the enlargement by rscale and colorR). In other words `n = nu_EN + ep − shift`.
The relative error between the float32 values of `nis_pos`, `nis_vel` and the original float64 values is about 6e-8; the `stats_win[W].nis_mean` recomputed in memory (float64) has been compared bit by bit with the series mean by the simulation side (a run that fails the comparison makes the whole world fail, and nothing is written to disk).

**The R\* cells (`rstar`, `rstar_ng`) store only the last execution** (the intermediate executions of the tuning are not stored); the series corresponds to the `rv` recorded in the jsonl.

## 6. `<drive>_s<seed>.done`

JSON, written last (written as `.tmp` and then renamed). Content:

```
{
 "drive": ..., "seed": ..., "world": "<drive>_s<seed>", "mode": "formal"|"baseline"|"smoke",
 "n_cells": <number of jsonl lines>, "secs": <wall-clock seconds of the world>, "secs_per_cell": {"<label>@<setting>": filter seconds, ...}, "secs_prepare": {"<label>": prepare seconds, ...},
 "python": "3.12.3", "numpy": "...", "scipy": "...", "manifest_sha": "<sha256 of the R2 manifest, or an empty string (smoke)>",
 "tend": 1500.0, "pool_digest": "<noise-pool digest>", "rtable_sha256": "...", "toff_sha256": "...",     (identity when this world was run; must be identical when resuming)
 "files": {
   "<drive>_s<seed>.jsonl":      {"bytes": N, "sha256": <file hash>, "digest": <content digest>},
   "<drive>_s<seed>.forks.npz":  {"bytes": N, "sha256": ..., "digest": ...},
   "<drive>_s<seed>.series.npz": {"bytes": N, "sha256": ..., "digest": ...}
 }
}
```

- `sha256`: hash of the file bytes (the zip container contains timestamps, so the npz files of a re-run of the same world have different sha256; **do not use it to compare reproducibility**).
- `digest` (**content digest**, reproducible across processes and numbers of shards): for jsonl it is the sha256 of the file bytes (the content has no timestamp); for npz it is the sha256 obtained by feeding, for the **sorted keys** in order, `key` (UTF-8), `\0`, `dtype.str`, `\0`, `str(shape)`, `\0`, and the bytes of the C-contiguous array (`arr.tobytes()`). Implementation: `coast.r2.content_digest_npz(path)`.
- A world counts as complete when: `.done` exists, its `mode`, `manifest_sha`, `tend`, `pool_digest`, `rtable_sha256`, `toff_sha256`, `python`, `numpy` and `scipy` are the same as in this execution, and all three files exist with sizes and sha256 matching those in `.done`. A world for which `.done` exists but the identity or the files do not match is **neither skipped nor overwritten**; that shard refuses to run and lists these worlds (the user decides whether to clear the old output).

## 7. How to find the data from (drive, seed, cell label)

```python
import json, numpy as np
W = "<out>/worlds"; tag = f"{drive}_s{seed}"
cells = [json.loads(l) for l in open(f"{W}/{tag}.jsonl")]
rec = next(c for c in cells if c["label"] == "gap:4" and c["setting"] == "cal")
forks = np.load(f"{W}/{tag}.forks.npz");  cols = list(forks["cols"]);  F = forks[rec["fork_key"]]     # (nfork, 41)
ser = np.load(f"{W}/{tag}.series.npz");   k = rec["series_key"]
t, ci, status, X = ser[k + ":t"], ser[k + ":ci"], ser[k + ":s"], ser[k + ":x"]
nis_pos = X[:, list(ser["cols"]).index("nis_pos")]
```

- Whether the world of some drive and seed exists: look at `<tag>.done`.
- Fault-free baseline: `label == "base"` (same world, same `setting`). Pairing: within the same world, `(label, setting)` against `("base", setting)`; use `ci` for the series and `t_abs` for the forks.
- World list: fault worlds = 17 drives (`c2.list_drives()` sorted) × seeds 3003..3008; calibration group = seeds 3009..3024; check group = seeds 3025..3040. The `mode` field is consistent with the seed.
- Space: about 2.7 GB expected in total (the series about 1.8–2.3 GB compressed); the series and fork files stay in the private environment and are not published (`*.npz` is excluded by `.gitignore`).

## 8. Precision and reproducibility

- With the same code and the same environment (the Python, numpy and scipy versions are in the manifest), the **content digests** of the three outputs of the same world are independent of the number of shards, the process, and the execution order (the test of §8.4 point 8).
- The float32 columns in the series are direct casts of the float64 results; `t` is float64; `ci` and `status` are integers.
- Floating-point numbers in the jsonl are Python `repr` (exact round trip).

---

## Change log

- 2026-11-27 (when the implementation was complete, compared with the first draft):
  1. `.done` has one more field, `secs_prepare` (prepare seconds of each label); the first draft had only `secs_per_cell`.
  2. `env.txt` has no git commit (the simulation side does no git operations; the version is identified by the manifest sha256). Design §10 says "versions, CPU, git commit".
  3. `t_abs` stores the filter absolute time `tt[k]` of that fork instant itself, not a recomputation as `t + tt[0]` (the two differ by a floating-point rounding of about 1e-7 s, far below the pairing tolerance of 0.002 s).
  4. `stats_win["bias"]` of `biasdrift_late` = the monitoring segment `t ≥ max(t_stat0, t_tr0 + 860 s)` (descriptive); design §2.3 says "stats_win["bias"] is not used for this class", which means that the statistics of W always use the `init` window; the field is still written as usual.
  5. The cells of the smoke mode (seed 5001) = `base@cal`, `gap:4@cal`, `biasdrift_late:16@cal` (3 cells, each with a series and forks). The format of the other cells is guaranteed by the same code path and is covered by `tests/test_r2.py` and `scripts/r2_run.py --mode regress`.
  6. Measured (complete cells of drive 0 and drive 8, seed 5001; the output was used only for timing and its values were not inspected): the 6 files of a fault world total about 13.9 to 14.9 MB (series 13.3–14.3 MB, forks 0.39–0.41 MB, jsonl 0.17–0.18 MB); a baseline-only world is about 0.89 MB; the series length n_epoch is 1102 (drive 0) to 1180 (drive 8).
- 2026-11-27 (after the code review):
  7. Each jsonl record (of a successful cell) has one more field, `rho` (`{"init", "bias"}`, definition in the table of §3); the other fields and the format of the series and fork files are unchanged. `stats` / `stats_win` have no added keys (the regression compares `stats_win` bit by bit, the new field is placed at the top level, and the field lists of regressions (A)(B) do not include `rho`: the first-round output does not have it).
  8. `.done` has more fields, `tend`, `pool_digest`, `rtable_sha256`, `toff_sha256` (for the identity check on resuming); `manifest_sha`, `python`, `numpy`, `scipy`, `mode` are carried over.
  9. The output directory has more entries, `lock_<i>_<N>` and `run_config_<mode>.json` (ignored by the analysis side); after a failed world is re-run successfully, `errors/<tag>.txt` is deleted (a file in `errors/` = that world is still failing now).
- 2026-11-27 (after the second-round re-review):
  10. Each jsonl record (of a successful cell) has one more field, `trRp_EN` = `float(Rp[0,0] + Rp[1,1])` (rv already multiplied in, float64); the denominator of `rho` is now written explicitly as this field, and all hard-coded "3.381" are removed (3.381 is a rounded value, the true sum is 3.38019, and recomputing ρ with it gives a relative error of about 3e-3). The definition of `rho` is unchanged.
