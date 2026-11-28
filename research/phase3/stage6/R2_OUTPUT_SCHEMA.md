# R2 模擬端輸出格式說明（給分析端讀；寫於實作之前，實作時若偏離會更新並記在檔尾「變更紀錄」）

對象：`scripts/r2_run.py` 產生的輸出目錄（正式跑是 `runs/r2_formal_20261128/`；冒煙是 `runs/r2_smoke/`）。依據：`R2_DESIGN.md` §2.4、§8、§10。
本文件是模擬端與分析端之間的合約。欄位名稱、dtype、shape、單位、鍵名以此為準。

---

## 1. 目錄結構

```
<out>/
  worlds/
    <drive>_s<seed>.jsonl          一個世界的全部格子，一格一行（JSON）
    <drive>_s<seed>.forks.npz      一個世界的全部分叉陣列（壓縮 npz）
    <drive>_s<seed>.series.npz     一個世界的全部逐時刻序列（壓縮 npz）
    <drive>_s<seed>.done           世界完成標記（JSON；最後才寫；含三檔的 digest）
  errors/<drive>_s<seed>.txt       失敗世界的例外堆疊（失敗的世界不產生 worlds/ 下的任何檔；同一世界之後成功重跑時此檔會被刪除）
  lock_<i>_<N>                     執行中的 shard 的鎖檔（行程編號、啟動時間）；正常結束時刪除；分析端忽略
  run_config_<mode>.json           該 mode（formal／baseline）第一次開跑時記下的 seed 清單；分析端忽略
  env.txt                          版本、CPU 數、manifest sha256、開跑時間（第一個 shard 開跑時建立；沒有 git 提交，見變更紀錄）
  log_*.txt                        各 shard 的標準輸出（shell 重導向）
  （之後由分析端產生：merged/、R2_OUTPUT_MANIFEST.json、report_r2.md、result_r2.json）
```

- `<drive>` 是 `c2.list_drives()` 的名稱（例如 `2020-05-14-US-MTV-1`），`<seed>` 是十進位整數（例如 `3003`）。檔名例：`2020-05-14-US-MTV-1_s3003.jsonl`。
- **一個世界 = (drive, seed)。** 世界要嘛四個檔都在（`.done` 存在）、要嘛只有 `.tmp`（殘檔，續跑時會被重做；分析端只讀有 `.done` 的世界，不要讀 `.tmp`）。
- 世界組別由 seed 決定（常數在 `r2.py` 頂部）：
  - 故障世界：seed 3003 到 3008（17 drive × 6 = 102 個世界，每個 **100 格**）；
  - 校正組：seed 3009 到 3024（17 × 16 = 272 個世界，每個 **6 格**）；
  - 驗證組：seed 3025 到 3040（272 個世界，每個 **6 格**）；
  - 冒煙：seed 5001（不屬於任何分析）。
- 一個世界的 jsonl 的 `mode` 欄：`"formal"`（故障世界）、`"baseline"`（校正與驗證組）、`"smoke"`。

## 2. 格子清單（`(label, setting)`）

`label` 是故障水準：`base`（無故障）或 `<cls>:<val>`，`val` 用 `%g` 格式（`c2.fault`）：例 `delay:0.5`、`lever:16`、`qscale:0.1`、`qscale:3`、`rscale:4`、`biasdrift:16`、`gap:4`、`transpose:1`、`yaw90:1`、`delay:0.001`、`biasdrift_late:16`。
`setting` 是 R 設定與閘設定：`cal`（rv=1.0）、`cons`（rv=4.0）、`rstar`（每 run 調 rv 使 NIS 平均≈2）、`rfix`（rv=0.55，R2 新增）；後綴 `_ng` = 新息閘關（`cal_ng`、`rstar_ng`）。rv 是變異數的倍率，位置與速度同乘。

**只跑基準的世界（校正組、驗證組）**：1 個 label × 6 個 setting = 6 格：
`base@cal`、`base@cons`、`base@rstar`、`base@cal_ng`、`base@rstar_ng`、`base@rfix`。

**故障世界**：39 + 3 個 label，100 格（= run 1 的 85 格 + 15 格新增）。完整清單（由 `r2.plan_r2()` 產生，順序即 jsonl 的行序）：

| label | setting（新增的格以 **粗體** 標示） |
|---|---|
| base | cal, cons, rstar, cal_ng, rstar_ng, **rfix** |
| delay:0.1、delay:0.2 | cal |
| delay:0.3 | cal, rstar |
| delay:0.5 | cal, rstar, cons, **rfix** |
| lever:0.5、1、2、4 | cal, cal_ng |
| lever:8 | cal, rstar, cal_ng, rstar_ng |
| lever:16 | cal, rstar, cons, cal_ng, rstar_ng |
| offset:0.5、1、2、4 | cal |
| offset:8 | cal, rstar |
| offset:16 | cal, rstar, cons |
| colorR:5、15 | cal |
| colorR:45 | cal, rstar |
| colorR:120 | cal, rstar, cons |
| qscale:0.1、qscale:0.3 | cal, **cons, rstar, rfix** |
| qscale:3 | cal, rstar |
| qscale:10 | cal, rstar, cons |
| rscale:0.5、1.5 | cal, cal_ng |
| rscale:2.5 | cal, rstar, cal_ng, rstar_ng |
| rscale:4 | cal, rstar, cons, cal_ng, rstar_ng |
| biasdrift:1、3 | cal |
| biasdrift:6、biasdrift:16 | cal, rstar（k=16 另有 cons）, **rfix**（兩者都有） |
| gap:0.5、1 | cal |
| gap:2 | cal, rstar, **rfix** |
| gap:4 | cal, rstar, cons, **rfix** |
| transpose:1、yaw90:1 | cal, rstar, cons |
| **delay:0.001** | **cal**（無分叉，見 §3） |
| **biasdrift_late:6、biasdrift_late:16** | **cal** |

（bias k=6 的 setting 是 cal, rstar, rfix；bias k=16 是 cal, rstar, cons, rfix。）

- 若某個故障格的 `prepare` 失敗（初始化找不到對齊，`"failed" in init`），jsonl 該 label 只有**一行**：`{drive, seed, cls, val, label, setting: "all", init: {...}, failed: true}`，沒有 stats、沒有 fork/series 鍵、`mode`、`phone` 照常加上。run 1 的 102 個世界沒有這種情形。
- 初始化沒通過閘（`init.accepted == false`）但沒有失敗的格子仍照常跑、照常存；A3（只分析基準通過閘的世界）由分析端判斷，用 `base@cal` 的 `init.accepted`（與 `c2_analysis.py:128-135` 同法）。

## 3. `<drive>_s<seed>.jsonl`

每行一個 JSON 物件（Python `json.dumps`，允許 `NaN`、`Infinity`；讀取時用 Python `json.loads` 即可）。欄位 = run 1 的 `c2.cell_record` 欄位（`c2.py:424-437`）加新增欄位。**內容完全由 (drive, seed, 程式版本) 決定，沒有時間戳或耗時欄位**（耗時在 `.done`）。

沿用 run 1 的欄位（定義同 run 1）：

| 欄 | 型別 | 說明 |
|---|---|---|
| `drive`、`seed` | str、int | |
| `noise` | str | 恆為 `"boot"` |
| `t_off` | float | 窗起點（s），取自 `runs/c2_supp_20261030/toff.json`（固定值；300.0 或 0.0） |
| `cls`、`val`、`label` | str、float/null、str | `cls` 為 `none`、`delay`、`lever`、`offset`、`colorR`、`qscale`、`rscale`、`biasdrift`、`gap`、`transpose`、`yaw90`、`biasdrift_late`；基準的 `val` 為 null |
| `setting` | str | 見 §2 |
| `rv` | float | 該格濾波器的 R 變異倍率（rstar 為調出來的值） |
| `donor` | str | donor 日期（`YYYY-MM-DD`） |
| `gate` | bool | 新息閘是否開 |
| `init` | dict | `accepted`(bool)、`psi`、`sd_deg`、`t_start`(s，相對 `tt[0]`)、`branch`、`static_ok`、`ks`、`nmov`、`yaw_err0`(deg) |
| `stats` | dict | `n_upd`、`nis_mean`、`nis_med`、`along_mean`、`corr_nis_speed`、`n_rej`；統計窗 = 被接受（`status=1`）且 `t ≥ t_stat0` 的更新（即 `init` 窗） |
| `stats_win` | dict | `{"init": {同 stats}, "bias": {n_upd, nis_mean, nis_med, along_mean, corr_nis_speed}}`。`bias` 窗 = `t ≥ t_eff0`。**`biasdrift` 類（k=1,3,6,16）的 `t_eff0` = `tr.t0 + 360 s`（run 1 同）；`biasdrift_late` 類的 `t_eff0` = `max(t_stat0, tr.t0 + 860 s)`（監測段）；其他類 `t_eff0 = max(t_stat0, tr.t0 + 360 s)`，與 `init` 窗內容相同或略短，不使用** |
| `nfork`、`nfork_eff` | int | 分叉個數；`in_eff = 1` 的分叉個數 |
| `cov`、`cov_eff` | dict | 鍵 `"1","2","5","10","20","30","45","60"`（JSON 會把整數鍵轉成字串）；值為覆蓋率（0 到 1）或 NaN |
| `unhealed_rate`、`yaw_fork_med`、`e0_med` | float | 同 run 1 |
| `rstar_conv`、`rstar_nev`、`rstar_nis_tuned` | bool、int、float | **只在 `setting` 為 `rstar`、`rstar_ng` 的格有** |

新增欄位：

| 欄 | 型別 | 說明 |
|---|---|---|
| `world` | str | `"<drive>_s<seed>"`，等於檔名主體 |
| `mode` | str | `"formal"`／`"baseline"`／`"smoke"` |
| `phone` | str | 該 drive 用的手機（`c2.pick_phone`） |
| `fork_key`、`fork_file` | str | 分叉陣列在 `fork_file`（檔名，位於 `worlds/`）裡的鍵；**`delay:0.001@cal` 沒有這兩欄（不做分叉）**，其他成功的格都有 |
| `series_key`、`series_file` | str | 序列在 `series_file` 裡的鍵前綴（見 §5）；所有成功的格都有 |
| `n_epoch` | int | 序列長度（該 run 內的 GNSS 更新時刻數，含被閘略過與強制接受者）；等於 `series_key:t` 的長度 |
| `t_stat0` | float | 統計窗起點，濾波器絕對時間（s；`tt[kb] + 120`） |
| `t_eff0` | float | `bias` 窗起點（見上），濾波器絕對時間 |
| `t_tr0` | float | 軌跡起點 `tr["t0"]`（濾波器絕對時間 s）。`biasdrift`／`biasdrift_late` 的起效時間是 `t_tr0 + 300 s`／`t_tr0 + 800 s`，漸入 60 s；X1 的參考段 = 被接受更新中 `t_stat0 ≤ t < t_tr0 + 800`，監測段 = `t ≥ t_tr0 + 860` |
| `n_epoch_acc` | int | 序列中 `status ∈ {1, 2}` 的更新數（= 濾波器實際執行位置更新的次數） |
| `trRp_EN` | float | 該格實際使用的位置量測噪聲共變異數的東、北對角元素之和 `Rp[0,0] + Rp[1,1]`（float64；**rv 已乘入**；= rv × R 表的東北變異和，R 表的和約 3.3802 m²，不是四捨五入的 3.381）。`rho` 的分母。 |
| `rho` | dict | `{"init": float, "bias": float}`（無更新時為 NaN）。**模擬當下的 ρ**（設計 §5.8 第 2 點用）：窗內被接受（`status = 1`）的位置更新，各自在**更新前**取 ρ_k = tr(H P Hᵀ)_EN ÷ tr(R_p)_EN = (P[0,0] + P[1,1]) ÷ (R_p[0,0] + R_p[1,1]) = ÷ `trRp_EN`，P 是濾波器位置更新前的共變異數（記憶體內 float64，轉 float32 之前），**R_p 已乘上該格的 rv**（R_p = rv × R_cal；分母 = 該格的 `trRp_EN`）；`init` = 在 `t ≥ t_stat0` 的這些更新上的 ρ_k 的**中位數**，`bias` = 在 `t ≥ t_eff0` 的這些更新上的中位數（`t_stat0`、`t_eff0` 見下）。定義與 `c5_b1.LogEKF` 相同（只差：LogEKF 取全部被執行的更新且以更新個數切暖機；這裡取與 NIS 統計相同的被接受更新集合）。由序列重算：ρ_k = (S_EE + S_NN − `trRp_EN`) ÷ `trRp_EN`（**用該格 jsonl 的 `trRp_EN`，不要用任何寫死的常數**），再對 `status == 1 & t ≥ t0` 取中位數；與 `rho` 相符到 1e-5（float32 序列；float64 為 1e-9） |

`fork_key`＝`series_key`＝`"<label>@<setting>"`（例 `bias:16@cal`、`base@rstar_ng`）。

## 4. `<drive>_s<seed>.forks.npz`

- 鍵 `cols`：`<U` 字串陣列，**41 個欄名**（分叉陣列的欄順序）：
  `c2.FORK_COLS` 原 32 欄，順序不變：`t, e0, yaw_err, spd, dgap, in_eff, nrej_cum, nupd_cum, err1, err2, err5, err10, err20, err30, err45, err60, nees1, …, nees60, cov1, …, cov60`；
  再加 `t_abs`、`trP1, trP2, trP5, trP10, trP20, trP30, trP45, trP60`（共 9 欄）。
- 每個有分叉的格一個鍵 `<label>@<setting>`（= jsonl 的 `fork_key`），值是 **float64、shape (nfork, 41)**（nfork 為該格的分叉個數，約 16 到 23；可為 0，此時 shape (0, 41)）。
- 欄位意義與單位：
  - `t`：分叉時刻，相對 `tt[0]`（濾波器時間軸起點）的秒數；`t_abs`：分叉時刻的濾波器絕對時間（秒，約 1.6e9），= 該時刻的 `tt[k]`。**配對鍵一律用 `t_abs`**（同世界兩格以 `t_abs` 最近鄰、|Δ| < 0.002 s 為匹配；delay 類的 `t` 因 `tt[0]` 平移而不能用）。
  - `e0`：分叉瞬間水平位置誤差（m）；`yaw_err`：偏航誤差（度）；`spd`：真值速度（m/s）；`dgap`：距最近一次 gap 結束的時間（s；沒有 gap 為 NaN）；`in_eff`：分叉是否在窗口內（0／1；窗口見 §3 的 `t_stat0`、`t_eff0` 規則：`biasdrift` 與 `biasdrift_late` 用 `t_eff0`，其他類用 `t_stat0`）；`nrej_cum`、`nupd_cum`：累計被略過／被執行的位置更新數。
  - `err{T}`：中斷 T 秒後的水平位置誤差（m）；`nees{T}`：同時刻的 NEES（無因次，用 `g.P[0:2,0:2]`）；`cov{T}`：`nees{T} ≤ χ²₂(0.95)` 為 1.0、否則 0.0；沒有該 T 的記錄為 NaN。T ∈ {1,2,5,10,20,30,45,60}。
  - `trP{T}`：中斷 T 秒後位置共變異數的東北跡 `P[0,0] + P[1,1]`（m²）。
- 分叉條件（沿用 run 1）：每 60 s 一個、真值速度 < 3 m/s 略過、暖機 120 s、中斷 60 s。

## 5. `<drive>_s<seed>.series.npz`

- 鍵 `cols`：`<U` 字串陣列，32 個欄名（`x` 的欄順序，見下）。
- 每個成功的格有四個鍵（`<key>` = jsonl 的 `series_key` = `<label>@<setting>`；鍵名含 `:` 與 `@`，直接當字串用）：

| 鍵 | dtype | shape | 說明 |
|---|---|---|---|
| `<key>:t` | float64 | (n,) | 濾波器時間（s，epoch 秒，約 1.6e9），每個 GNSS 更新時刻一個（`c2.py:334` 的 `t`）；遞增 |
| `<key>:ci` | int32 | (n,) | 該 GNSS 時刻在世界 GNSS 時間軸 `w.Tc` 的索引。**逐時刻配對鍵**：同世界不同格的同一個 GNSS 時刻 `ci` 相同（不同格的起點可不同，用 `ci` 對齊，不要用 `t`） |
| `<key>:s` | int8 | (n,) | `status`：0 = 位置更新被新息閘略過；1 = 被接受（`nis_pos ≤ 18.42` 或閘關）；2 = 連續略過 5 次後強制接受。**進入統計（`stats`／`stats_win`）的更新 = `status == 1` 且 `t ≥ t_stat0`（init 窗）或 `t ≥ t_eff0`（bias 窗）**；`status == 2` 與 0 不進 |
| `<key>:x` | float32 | (n, 32) | 逐時刻量，欄順序 = `cols` |

`n` = jsonl 的 `n_epoch`，約 1,000 到 1,300（濾波器自起跑後的每個 GNSS 時刻都記，**包含 `t < t_stat0` 的暖機期**與被略過者）。每 run 約 141 B × n。

`x` 的 32 欄（順序固定；單位）：

| # | 欄 | 單位 | 定義（時刻 k） |
|---|---|---|---|
| 0 | `nis_pos` | – | 位置 NIS（東北 2 維）：`z[:2]ᵀ S2⁻¹ z[:2]`，`z = Pc − f.p`（更新前），`S2 = (Hp P Hpᵀ + Rp)[:2,:2]` |
| 1 | `nis_vel` | – | 速度 NIS（2 維）：位置更新**之後**、速度更新之前：`zv = Vm − f.v[:2]`，`Sv = Hv P⁺ Hvᵀ + Rv`。位置更新被略過（`s = 0`）時 P⁺ = P |
| 2–4 | `nu_E, nu_N, nu_U` | m | 位置新息向量（更新前）`z` |
| 5–8 | `S_EE, S_NN, S_EN, S_UU` | m² | 位置新息共變異數 S（更新前）的元素。`trS_EN = S_EE + S_NN`；`trHPHt_EN = S_EE + S_NN − trRp_EN`（`trRp_EN` = rv × tr(R_cal,EN)，在 jsonl 該格的紀錄裡，約 rv × 3.3802 m²） |
| 9–10 | `nuv_E, nuv_N` | m/s | 速度新息向量 `zv`（位置更新之後、速度更新之前） |
| 11–13 | `Sv_EE, Sv_NN, Sv_EN` | (m/s)² | 速度新息共變異數 `Sv` 的元素 |
| 14–16 | `rpos_E, rpos_N, rpos_U` | m | **兩次更新都做完之後**的位置殘差 `Pc − f.p`；`s = 0` 時為 NaN |
| 17–18 | `rvel_E, rvel_N` | m/s | 兩次更新都做完之後的速度殘差 `Vm − f.v[:2]` |
| 19–20 | `ep_E, ep_N` | m | 更新前預測位置誤差：`f.p[:2] − w.pc[ci, :2]`（預測減真值；真值是 IMU 點軌跡） |
| 21–22 | `shift_E, shift_N` | m | 量測相對真值的確定性位移：lever arm 為旋轉後的 `(cs·lx − sn·ly, sn·lx + cs·ly)`（`cs, sn = cos, sin(th_c[ci])`），offset 為常數 `(0.7071·v, 0.7071·v)`，其他故障為 0 |
| 23–24 | `vf_E, vf_N` | m/s | 更新前的濾波器速度 `f.v[:2]` |
| 25–27 | `ba_x, ba_y, ba_z` | m/s² | 更新前的加速度計偏置估計 `f.ba` |
| 28–30 | `bg_x, bg_y, bg_z` | rad/s | 更新前的陀螺偏置估計 `f.bg` |
| 31 | `chib` | – | 偏置 χ²：`baᵀ P_ba⁻¹ ba + bgᵀ P_bg⁻¹ bg`（更新前；同 `c2_supp_lib.run_filter_ex`） |

恆等式（分析端可用）：`nu_{E,N} = n − e`，`e = ep − shift`，`n` = 量測噪聲（含 rscale 的放大與 colorR）。換言之 `n = nu_EN + ep − shift`。
`nis_pos`、`nis_vel` 的 float32 值與 float64 原值的相對誤差約 6e-8；在記憶體內（float64）重算的 `stats_win[W].nis_mean` 與序列平均已由模擬端逐位比對過（不過的 run 讓整個世界失敗，不落檔）。

**R\* 格（`rstar`、`rstar_ng`）只存最後一次執行**（調參過程的中間執行不存）；序列對應 jsonl 記的 `rv`。

## 6. `<drive>_s<seed>.done`

JSON，最後才（以 `.tmp` 再改名的方式）寫入。內容：

```
{
 "drive": ..., "seed": ..., "world": "<drive>_s<seed>", "mode": "formal"|"baseline"|"smoke",
 "n_cells": <jsonl 行數>, "secs": <世界牆鐘秒>, "secs_per_cell": {"<label>@<setting>": 濾波秒, ...}, "secs_prepare": {"<label>": prepare 秒, ...},
 "python": "3.12.3", "numpy": "...", "scipy": "...", "manifest_sha": "<R2 manifest 的 sha256 或空字串（smoke）>",
 "tend": 1500.0, "pool_digest": "<噪聲池 digest>", "rtable_sha256": "...", "toff_sha256": "...",     （跑這個世界時的身分；續跑時必須與本次相同）
 "files": {
   "<drive>_s<seed>.jsonl":      {"bytes": N, "sha256": <檔案雜湊>, "digest": <內容 digest>},
   "<drive>_s<seed>.forks.npz":  {"bytes": N, "sha256": ..., "digest": ...},
   "<drive>_s<seed>.series.npz": {"bytes": N, "sha256": ..., "digest": ...}
 }
}
```

- `sha256`：檔案位元組的雜湊（zip 容器含時間戳，同一世界重跑的 npz 檔案 sha256 不同，**不要用它比對可重現性**）。
- `digest`（**內容 digest**，跨行程、跨 shard 數可重現）：jsonl 為檔案位元組的 sha256（內容不含時間戳）；npz 為對**排序後的鍵**依序餵入 `key`（UTF-8）、`\0`、`dtype.str`、`\0`、`str(shape)`、`\0`、C 連續的陣列位元組（`arr.tobytes()`）的 sha256。實作：`coast.r2.content_digest_npz(path)`。
- 世界算完成的條件：`.done` 存在、其中的 `mode`、`manifest_sha`、`tend`、`pool_digest`、`rtable_sha256`、`toff_sha256`、`python`、`numpy`、`scipy` 與本次執行相同，且三個檔都存在、大小與 sha256 與 `.done` 相符。`.done` 存在但身分或檔案不符的世界**不會被跳過也不會被覆寫**，該 shard 拒跑並列出這些世界（由使用者決定是否清掉舊輸出）。

## 7. 如何由 (drive, seed, 格子標籤) 找到資料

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

- 某 drive 的某 seed 的世界存在與否：看 `<tag>.done`。
- 無故障基準：`label == "base"`（同世界、同 `setting`）。配對：同世界內以 `(label, setting)` 對 `("base", setting)`；序列用 `ci`，分叉用 `t_abs`。
- 世界清單：故障世界 = 17 drive（`c2.list_drives()` 排序）× seed 3003..3008；校正組 = seed 3009..3024；驗證組 = seed 3025..3040。`mode` 欄與 seed 一致。
- 空間：預計整體約 2.7 GB（序列約 1.8–2.3 GB 壓縮後）；序列與分叉檔只留私有環境，不公開（`*.npz` 已被 `.gitignore` 排除）。

## 8. 精確度與重現性

- 同一程式、同一環境（Python、numpy、scipy 版本在 manifest），同一世界的三個輸出的**內容 digest** 與 shard 數、行程、執行順序無關（§8.4 第 8 點的測試）。
- 序列中的 float32 欄是 float64 計算結果直接轉型；`t` 為 float64；`ci`、`status` 為整數。
- jsonl 內的浮點數是 Python `repr`（精確往返）。

---

## 變更紀錄

- 2026-11-27（實作完成時，與初稿對照）：
  1. `.done` 多了 `secs_prepare` 一欄（各 label 的 prepare 秒數）；初稿只有 `secs_per_cell`。
  2. `env.txt` 沒有 git 提交（模擬端不做 git 操作；以 manifest sha256 識別版本）。設計 §10 寫「版本、CPU、git 提交」。
  3. `t_abs` 存的是該分叉時刻濾波器的絕對時間 `tt[k]` 本身，不是 `t + tt[0]` 重算（兩者相差浮點捨入約 1e-7 s，遠小於配對容差 0.002 s）。
  4. `biasdrift_late` 的 `stats_win["bias"]` = `t ≥ max(t_stat0, t_tr0 + 860 s)` 的監測段（描述用）；設計 §2.3 寫「stats_win["bias"] 對這個類別不使用」，指的是 W 的統計一律用 `init` 窗；欄位仍照常寫出。
  5. 冒煙模式（seed 5001）的格子 = `base@cal`、`gap:4@cal`、`biasdrift_late:16@cal`（3 格，各有序列與分叉）。其他格的格式由同一程式路徑保證，並由 `tests/test_r2.py` 與 `scripts/r2_run.py --mode regress` 涵蓋。
  6. 實測（drive 0 與 drive 8、seed 5001 的完整格子，輸出僅供計時，未檢視數值）：故障世界 6 個檔合計約 13.9 到 14.9 MB（series 13.3–14.3 MB、forks 0.39–0.41 MB、jsonl 0.17–0.18 MB）；只跑基準的世界約 0.89 MB；序列長度 n_epoch 1102（drive 0）到 1180（drive 8）。
- 2026-11-27（程式審查後）：
  7. jsonl 每筆（成功的格）多一欄 `rho`（`{"init", "bias"}`，定義見 §3 表）；其他欄位、序列與分叉檔的格式不變。`stats`／`stats_win` 沒有加鍵（迴歸比對 `stats_win` 逐位，新欄放在最上層，迴歸 (A)(B) 的欄位清單不含 `rho`：第一輪輸出沒有它）。
  8. `.done` 多了 `tend`、`pool_digest`、`rtable_sha256`、`toff_sha256`（續跑身分檢查用）；`manifest_sha`、`python`、`numpy`、`scipy`、`mode` 沿用。
  9. 輸出目錄多了 `lock_<i>_<N>` 與 `run_config_<mode>.json`（分析端忽略）；失敗世界成功重跑後 `errors/<tag>.txt` 會被刪除（`errors/` 裡有檔 = 該世界目前仍失敗）。
- 2026-11-27（第二輪複審後）：
  10. jsonl 每筆（成功的格）多一欄 `trRp_EN` = `float(Rp[0,0] + Rp[1,1])`（rv 已乘入，float64）；`rho` 的分母改明寫為這個欄位，所有寫死的「3.381」改掉（3.381 是四捨五入值，真值和為 3.38019，用它重算 ρ 會有約 3e-3 的相對誤差）。`rho` 的定義不變。
