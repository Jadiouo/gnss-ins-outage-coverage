# C5 設計：論文 A 第二濾波器，第一階段（b1 與 HPHᵀ/R_p 量測）定稿版

日期：2026-11-06。狀態：**程式與測試完成，尚未凍結。** 凍結、開 kernel、跑正式種子都要等作者確認（§11）。
依據：`SECOND_FILTER_PLAN_v2.md`（下稱 v2）、`white_review_20261106.md`（第 1 輪，M1–M6）、`white_review_round2_20261106.md`（第 2 輪，M-A 至 M-D、S1–S8，下稱 R2）。
本文件寫成時**沒有跑任何正式種子（1000–1011）的 b1 輸出**，沒有下載第三方程式碼，沒有送 Kaggle。實作進度與驗證見 `implementation_notes_20261106.md`。
階段 2（KF-GINS）不在本文件範圍，只保留 §6 的 GO / NO-GO 規則。

標示約定：「事實」= 讀程式或實跑所得；「推論」= 推理，沒有在真實管線量測；「找不到」= 查過沒有。

## 1. 要回答什麼

A 的結論（某些故障使 T = 10、30 s 的中斷覆蓋破壞，位置 NIS 看不到）是在**一個**濾波器上量的。階段 1 用同一個模擬器、同一個凍結的初始化、同一份 `c2.run_filter`，只改一件事：**拿掉 Doppler 速度更新（b1）**，回答兩個問題：

1. 傷害一側與可見度一側在 b1 是否仍成立？（§4、§5 的機械判定）
2. A 的濾波器與 b1 的 ρ = tr[(HPHᵀ)_EN] / tr[(R_p)_EN] 是否支持「速度更新使位置 NIS 對慢偏移不敏感」？（§5.4）

名稱：稿件與 §8 把 b1 稱為「**結構敏感度檢查**」，不稱「獨立複製」（R2 S7）。

## 2. 實作（事實，已測）

- `src/coast/c5_b1.py`：`LogEKF(EKF)`（行為與 `EKF` 逐位相同，另在每次**執行的**位置更新前記 ρ）；`vel_update=False` 時速度更新（設計矩陣第 3–5 欄非零者）直接略過，即 b1；以 `patched_ekf()` 暫時替換 `c2.EKF`（同 `c2.transposed_alignment` 的做法），**不改 `c2.py`、`ekf.py`、`initialize.py`、`inject.py` 與 C3 凍結的 24 個檔**。`EKF.copy()` 建基底類別，所以分叉內只做傳播的濾波器不受影響。
- b1 仍用 Doppler 速度做初始化（`init_hybrid`）與 EKF 初速（`Vm[ib]`）；拿掉的只是之後的更新（R2 §5 第 2 點，揭露見 §8）。
- ρ 只記**實際執行**的位置更新（被新息閘略過的更新不會呼叫 `EKF.update`，而 `run_filter` 不複製也不改）。R2 M-D 4 建議含被略過者；做不到，**偏離**，緩解：每格同時存 `n_rej`。暖機切點 = 暖機後（`nprop ≥ 120 s × 50 Hz`，等同 `t ≥ t(init)+120 s`，差不超過一個取樣）。
- 雜訊池一律先轉 float32 再用（與 C2 正式版 Kaggle 的 bundle 相同）。**事實**：不轉的話本機與 C2 儲存值差約 1e-7，轉了差 1e-11（§9）。
- 世界、種子、`donor_rule="balanced"`、`choose_offset` 與 C2 相同；`choose_offset` 每 drive 每程序只算一次（只依 drive，結果與 `c2.run_world` 逐世界重算相同；R2 §4 小修正 1）。
- 每格 R 設定都是 `cal`（rv = 1，閘門開）；故障格的 R×1.5、×4 與 Q×0.3 是**故障**（rscale、qscale），不是 R 設定。

## 3. 格子、種子、世界

| 項目 | 內容 |
|---|---|
| 世界 | 17 drive × 種子 1000–1005 = 102 個故障世界（與 A 同批）；baseline-only 世界 1006–1011（102 個，只跑 b1 基線）|
| b1 格子（14）| 基線；delay 0.5；bias k = 1、3、6、16；gap 0.5、1、2、4 s；Q×0.3；R×1.5、×4；lever 8 m |
| A 的濾波器（5，只為 ρ 與回歸）| 基線；bias k = 6、16；gap 2、4 s。Δ 沿用 C2 凍結結果，不重做 |
| 不做 | Q×0.1、delay 0.1–0.3、offset、colorR、transpose、yaw90（對機制無資訊量）；全 38 級（76 指派）b1 擴充（v2 §9，預設不採納）|
| 冒煙 / 回歸用種子 | 冒煙：5000 系列（不在 1000–1011）。回歸：C2 儲存的 baseline-only 世界種子 1006，只跑 **A 的**濾波器（見 §9 偏離 1）|
| 不跑 | v2 §2.4 的 P2（種子 2000、2001 無故障基線）、P3（R×4 等 3 drive）：v2 只「允許」，R2 M-A 又把 V3 與 h 的來源改成 12 個無故障種子，P2 不再需要；P3 用 §5.2 的 V1/V2 於正式資料上檢查即可 |

家族：Holm m = 13 = 9 個核心點 + delay 0.5 @10/@30 + Q×0.3 @10/@30。核心點：bias k=3@30、k=6@10/@30、k=16@10/@30；gap 2 s@10/@30、4 s@10/@30。

## 4. 門檻（全部寫在 `c5_analysis.TH`，凍結 manifest 含該檔）

| 項目 | 值 | 備註 |
|---|---|---|
| 有害 | Δ_T ≤ −0.10（drive 均值，對 b1 自己的同世界基線配對）| 等號歸有害一側（U）|
| 檢定 | `c2_analysis.break_test`（單側 t，df = n_drive − 1）+ `holm`，α = 0.05，m = 13 | 沿用 C2 |
| 不可見 | 配對雙側 NIS 偵測力的 drive 叢集 bootstrap（2,000 次，固定種子 20261106）**單側 95% 上界 < 0.4** | 上界 = 0.4 歸 H-D。偵測力為 run 層、與 T 無關；窗口：bias drift 用 `bias`，其餘 `init` |
| 偵測門檻 | b1 的 12 個無故障種子（格內基線 1000–1005 + baseline-only 1006–1011）同 drive 種子對差分，雙側各 2.5% | R2 S2 採納（與 A 的 0.870 同母體）|
| G1 資訊量閘 | 半寬 h = `calibrate_pairs(…)["nis"]["hi"]`，init 與 bias 窗口各自 ≤ 1.5 × 0.870 = 1.305（等號通過）| R2 M-D 1；不再用 P2 |
| V1a | R×4：Δ_30 ≤ −0.10 且偵測力 ≥ 0.4 | 點估計（drive 平均）|
| V1b | R×1.5：偵測力 ≥ 0.8 | 點估計 |
| V1c | lever 8 m：偵測力 ≥ 0.25 | 點估計；失敗不算無效，封頂 P4 |
| V2 | Q×0.3：Δ_30 ≤ −0.10 | 點估計 |
| V3 | (a) b1 與 C2 對同一 (drive, 種子) 的 `init.accepted` **逐世界相同**，且 b1 通過率 ∈ [0.95, 1.00]；(b) 12 個無故障種子（204 run）上：T=30 覆蓋 ∈ [0.70, 0.99]、平均 NIS ∈ [0.3, 3.0]、split-half 假警報（單側、雙側各自）∈ [0.02, 0.10] | R2 M-A；split-half 程序同 `scripts/c2_analyze.py:92-101`。A 的值：覆蓋 0.923、NIS 1.27、假警報 0.041 / 0.059 |
| REG 回歸 | §7 | 取代 v2 的「P1 回歸逐位相同」|
| 複製 | n_HI ≥ 7 且 bias H-I ≥ 4/5、gap H-I ≥ 3/4，且 V1c 通過 | 新定（v2）|
| 不複製 | n_N ≥ 5 | 新定（v2）|
| 部分 | P4：V1c 失敗或 n_G ≥ 3；P1：非 P4 且 n_harm ≥ 7 且 n_HD ≥ 2（n_harm = n_HI+n_HD+n_G）；P2：其餘。**刪除 P3** | R2 M-C；7、2、3 為新定（§8）|
| ρ 機制門檻 | ρ_A ≤ 0.15、ρ_b1 ≥ 0.25、ρ_b1/ρ_A ≥ 2（等號通過；NaN 不通過）| 新定（v2）|

### 4.1 點的狀態（機械，先判 G1）

Holm 拒絕且 G1 失敗 → **G**；Holm 拒絕、G1 通過、上界 < 0.4 → **H-I**；Holm 拒絕、G1 通過、上界 ≥ 0.4 → **H-D**；未拒絕且點估計 ≤ −0.10 → **U**；其餘 **N**。五態互斥且完備（`classify_point`；測試窮舉所有布林與邊界）。

## 5. 判定（`c5_analysis.decide` / `stage2`，`c5_analyze.py` 機械算出，無人工判讀）

### 5.1 完整性閘（先於一切）
分析集 = 同世界 b1 基線通過凍結初始化閘的世界（A3）。若網格不全（drive 數、種子、缺世界、分析集內缺任一格，或 A 的 5 格缺）→ 判 **INCOMPLETE**，不給判定，stage 2 一律 NO-GO（不可判定），不得補跑調參。失敗的初始化紀錄視為「存在」（該世界該格不分析，同 C2）。

### 5.2 判定順序
1. **INVALID**：V1a、V1b、V2、V3、REG 任一失敗（不調參重跑）。
2. **REPLICATE（複製）**：見 §4。若結構條件成立但 V1c 失敗 → 往下落到 P4，不得寫「複製」。
3. **NOT_REPLICATE（不複製）**：n_N ≥ 5。9 個點上 7 + 5 > 9，與複製不可能同時成立（測試窮舉 126 × 70 × 2 種組合：每種只落一格）。
4. 部分：**P4**（V1c 失敗或 n_G ≥ 3）> **P1**（n_harm ≥ 7 且 n_HD ≥ 2）> **P2**（其餘）。

### 5.3 邊界（均由測試釘死）
Δ = −0.10 歸 U；上界 = 0.4 歸 H-D；h = 1.305 通過、1.3051 失敗；n_HI = 7（bias 4、gap 3）= 複製；n_N = 5 = 不複製；n_G = 3 = P4；n_harm = 7 且 n_HD = 2 = P1，n_harm = 6 或 n_HD = 1 → P2；ρ 三條件等號通過。

### 5.4 階段 2（KF-GINS）GO / NO-GO（機械套用，R2 S3 採納）

| 階段 1 結果 | 階段 2 |
|---|---|
| INVALID、INCOMPLETE | NO-GO（修程式錯誤；是否重新凍結由作者決定；不改門檻）|
| REPLICATE | GO（位置更新配置不是主因，剩餘問題是「自己寫的」）|
| NOT_REPLICATE | **GO**（R2 S3：傷害一側消失需要第三方證據；ρ 條件說明可見度，不解釋傷害消失，不套 ρ 規則）|
| P2、P4 | GO（階段 1 未排除結構無關）|
| P1 且 ρ 三條件成立 | NO-GO（機制已量到，推論：KF-GINS 同樣只用位置更新，預期重複 b1）|
| P1 但 ρ 條件不成立 | GO（機制未釘死）|

作者可推翻 NO-GO，須寫入進度檔並在稿件揭露。階段 2 的象限表（v2 §7）補一列（R2 S3）：b1 ∈ {P2, P4} 時只報 KF-GINS 的單獨判定，不得做機制歸因。

## 6. 預先預測（寫在階段 1 任何故障格輸出之前；推論）

- 預測於試跑前寫下：ρ_A ≈ 0.09、ρ_b1 ≈ 0.31（白方一維三狀態玩具模型，非量測）。**事後不改預測數字**。試跑值見 §8 第 4 點。
- b1 的 bias k = 16（可能 k = 6）由 H-I 變 H-D；b1 判 P1（本設計的 P1 定義正是 R2 M-C 為容納這個預測而訂，§8 第 6 點）。
- gap 2 s、k = 3@30 在 b1 仍多為 H-I。
- 若 b1 判 P1 且 ρ 門檻成立，§5.4 判階段 2 NO-GO。

## 7. 回歸測試（M-B）與冒煙

- **同程序（逐位）**：同一世界，未替換的 `c2.run_filter` 與 `patched_ekf(vel_update=True)` 的 `stats`、`stats_win`、`fork_arr` 逐位相同（pytest 與 kernel 內都做）。
- **對 C2 儲存值（容差）**：以 C2 baseline-only 世界（sorted 前 3 個 drive、種子 1006、A 的濾波器、`cal` 基線）重算：每個 T 的覆蓋指標逐一相等、`n_upd`、`n_rej` 相等；`nis_mean` 與全部分叉 `err*`、`nees*` 欄相對差 ≤ **1e-9**；`choose_offset` 結果等於儲存的 `t_off`。參考值在 `c5_regress_ref.json`（由 `scripts/c5_freeze.py --make-regress-ref` 從 C2 凍結輸出產生，列入 manifest）。
- kernel 先跑 `tests/test_c5_b1.py` 與回歸，任一失敗即 `sys.exit`，**不跑任何格子**；`c5_run.py` 的正式模式另拒絕（manifest 的 sha256 或雜訊池 digest 不符、種子不是預登記的）。C2 的 kernel 曾有 4 個失敗測試被記錄但沒擋跑，這裡改成擋。
- 冒煙：一個 drive、一個格子（基線，A 與 b1 各一次），種子 5000；`--mode smoke` 拒絕 1000–1011 的種子。

## 8. 揭露段（照實，供稿件 §4 與補充資料使用）

1. **時序**：門檻與判準由作者與 Claude 在**看過 A 的結果之後**、第二濾波器任何輸出出現**之前**定下。不得寫成「看結果前」而不加此限定。
2. **依 A 的結果選的**：9 個核心點取自 A 的 Table G 中 bias drift 與 IMU gap 兩群的穩定 H-I 指派（不是全部穩定 H-I；Q too small、delay、offset 的穩定 H-I 不在核心點內）。Table G 的分類（截斷 −0.10、0.4、18 組敏感度）本身是事後的。7、4、3、5、0.25、0.15、0.25、1.5 倍，以及 R2 新增的 n_HD ≥ 2、n_G ≥ 3、n_harm ≥ 7，同樣是依 A 或預測選的數字。
3. **76 個指派**：A 共 76 個指派；b1 只涵蓋其中 13 級 × 2 個 T = 26 個指派的子集，稿件須列出全部 76 個並標註哪些有第二濾波器的 run，未跑者不得暗示已測。**被排除的**：28 個邊界指派、Q too small 與 delay 兩個頭條群不在核心判準內。「複製」只涵蓋 bias drift 與 IMU gap 兩群中 A 證據最強的點；不得寫「第二濾波器複製了 A 的結論」。
4. **第 2 輪審查者已看過試跑值**：審查者在種子 5000（不在任何計畫種子集）對 3 個 drive 試跑 A 與 b1 的**基線**（無故障格），得到 ρ_A ≈ 0.092、ρ_b1 ≈ 0.61（玩具預測 0.31 的約兩倍）；基線覆蓋 0.84–1.00、NIS 1.0–1.7，落在 V3 區間內。這些數字在定稿前已被作者與 Claude 看到。**ρ 門檻（0.15、0.25、2）在該試跑前定下，沒有因此調整。**
   - 我（Claude，本文件撰寫者）的評估：沒有門檻被調整；但有兩點必須明寫。(i) 試跑值（0.092 / 0.61 / 比值約 6.6）距 ρ 門檻餘裕很大，所以 ρ 三條件在真實管線上幾乎必然成立，等於是「健全性檢查」而非嚴格檢驗；若作者想要有鑑別力的 ρ 門檻，須在凍結前收緊，而那會是看過試跑值後訂的新門檻，須同樣揭露（§11 問題 2）。(ii) V3 的覆蓋與 NIS 區間是依 A 的值訂的（並含 b1 試跑值），不是獨立先驗。
   - 本次實作的冒煙（種子 5000、drive 0、基線）我只讀了耗時、更新次數（含 n_rej）、初始化是否通過、窗口偏移；**沒有讀 ρ、NIS 或覆蓋的值**。
5. **同一批世界**：種子 1000–1005 與 A 相同，捐贈日效應（NIS 均值 89% 變異來自捐贈日）會被繼承；這是「同世界換濾波器」，不是獨立複製，不涵蓋模擬器。b1 仍用 Doppler 速度初始化。
6. **本版（R2 後）新增的、依預測或 A 結果訂的判定**：P1 的 n_harm ≥ 7 且 n_HD ≥ 2 是為了讓預先預測（k = 16 變 H-D、其餘 H-I → 7 H-I + 2 H-D）落在 P1 而訂（outcome-aware）。V3 初始化通過率區間 [0.95, 1.00] 是在知道 A 的 204 個基線世界全部通過之後改的。
7. **撰寫者與執行者**：計畫、適配器、分析由 Claude 撰寫與執行；凍結為**自記錄、無第三方時間戳**（同 `draft_A_v7.md:84`）。
8. **pilot / 冒煙後的程式修改**：凍結後任何程式修改須記錄雜湊、原因、修改前後的基線指標（R2 S7）；凍結前的修改：回歸發現雜訊池需轉 float32 才能與 C2 儲存值對得上（本機 1e-7 → 1e-11），已併入 `c5_b1.pool_from_arrays`，不是門檻調整。
9. **ρ 的範圍**：只含實際執行的位置更新（§2）；只用基線格（A 與 b1 各一值：run 內中位數 → drive 內中位數 → 跨 drive 中位數，限分析集，使用 1000–1005 的基線格）。其餘格的 ρ 只描述。

## 9. 對 R2 與 v2 的處理

### 9.1 必改（全部落實）

| 項 | 落實 |
|---|---|
| M-A V3 | 見 §4。初始化改為與 C2 逐世界比對 + 通過率 [0.95, 1.00]；其餘三項保留原值，改在 12 個無故障種子（204 run）上以 A 的程序計算 |
| M-B 回歸 | 見 §7 |
| M-C 部分複製 | 見 §4–§5，刪 P3，G1 先判，§5.4 表 |
| M-D 歧義 | G1 的 h：`calibrate_pairs(win=…)["nis"]["hi"]` + 12 種子；上界：`upper95`，2,000 次、種子 20261106；V1a/b/c、V2 用點估計；ρ 只用基線格（含/不含閘門略過者的偏離見 §2）；偵測門檻 12 種子 |

### 9.2 建議 8 條（S1–S8）

| 項 | 處理 |
|---|---|
| S1 殘留措辭 | 採納：本文件標題與 §6 寫「A 結果之後、第二濾波器輸出之前」；核心點寫「bias drift 與 IMU gap 兩群中 A 的穩定 H-I」（§8）|
| S2 偵測門檻母體 | 採納：12 個無故障種子 |
| S3 §5 不複製列 / §7 補列 | 採納：不複製 → GO；補列見 §5.4 末段 |
| S4 預先預測 | 採納：保留 0.31 並註明試跑值，不改預測 |
| S5 manifest 範圍 | 採納：`c5_freeze.FILES` 含 `c2.py`、`c2_analysis.py`、`ekf.py`、`synth.py`、`initialize.py`、`resamp.py`、`rtable.py`、`gsdc.py`、`delay.py`、`wls.py`、`models.py`、`paths.py`、C5 全部檔、`R_table.csv`、回歸參考、本設計檔；雜訊池以 digest（float32 內容的 sha256，zip 容器不確定性故不用檔案雜湊）入 manifest |
| S6 階段 2 的 V4 機械檢查 | **不採納於本階段**：V4 屬階段 2，階段 2 另行凍結時補（R2 也標明不擋本次凍結）|
| S7 揭露補充 | 採納：§8 第 4、5、6、8 點；b1 稱「結構敏感度檢查」|
| S8 單元測試 | 採納：R2 §2.2 的 S1–S10 全寫成測試（`tests/test_c5_b1.py`），含窮舉；kernel 內為必過閘 |

### 9.3 偏離計畫之處

1. **回歸的種子**：R2 M-B (c) 寫「3 個 drive × 種子 2000」，但 C2 儲存的輸出只有種子 1000–1011，種子 2000 沒有可比對的儲存值。改用種子 1006（baseline-only 世界）、sorted 前 3 個 drive，只跑 A 的濾波器（無 b1 輸出，不洩漏任何 b1 結果）。
2. **ρ 排除被閘門略過的更新**做不到（§2）。
3. **分叉檔不存**（C2 存了）：C5 分析不用，省空間；回歸在記憶體內比對。
4. **P2、P3 pilot 不跑**（§3）。
5. **描述性敏感度**只做 9 組（harm × visibility，pooled 門檻），沒有 within-donor 的另外一半（A 的 Table G 是 18 組）。

## 10. 成本與平台

**實測**（本機，Python 3.12.3、numpy 1.26.4、機器負載高；冒煙：drive 0、種子 5000、基線格，單程序）：prepare（faulted 資料 + `init_hybrid`）0.3 s；一次 `run_filter`（含分叉）6.8 s（A 與 b1 相同）；整個世界工作（含 `make_world` 與 `choose_offset`）17 s、2 格，推算 `make_world` + `choose_offset` 約 3 s。

**推算 Kaggle CPU**（推論）：C2 於 Kaggle 實測單次濾波 16.5 s（`C2_DESIGN.md` §12.8），本機 6.8 s → 比值約 2.4（本機比 Kaggle 快；比值含本機當時負載，不確定）。

| 項目 | 核心秒 / 世界 | 世界數 | 核心小時 |
|---|---|---|---|
| 故障世界：19 次濾波 + 14 次 prepare + 世界建置 = 19 × 16.5 + 14 × 0.7 + 7 | ≈ 331 | 102 | ≈ 9.4 |
| baseline-only：1 次濾波 + prepare + 世界建置 | ≈ 24 | 102 | ≈ 0.7 |
| 合計 | | | **≈ 10.1**（v2 估 12.8）；4 worker 牆鐘 **≈ 2.5 h**（v2 估 3.2 h）|

逐格只量了基線格；故障格的 `impose_*` 額外成本沒量（推論：與 prepare 同量級，可忽略）。單 worker 峰值記憶體沒量。本機估算（不建議）：≈ 4.2 核心小時。

**平台：Kaggle CPU（private、離線、無 GPU）。** 理由：(1) 工作是逐步 15×15 小矩陣的序列濾波，沒有可批次的維度；搬上 GPU 需重寫且會破壞與 A 的濾波器的數值對應，故無 GPU 收益（`gpu-center` 的「GPU 分擔 CPU」鼓勵在此不適用）；(2) 本機 RAM / swap 吃緊（2026-11-06 `status.sh`：swap 7.4 / 8 GiB），4 worker 長時間跑會影響使用者的程式；(3) C2 的儲存值是 Kaggle（Python 3.13）算的，回歸的 1e-9 容差在同平台上最有把握；(4) 既有的 kernel 建置流程（`c2_build_kernel.py`）與 GSDC 2020 開發集掛載可直接沿用；Modal、Colab 需另建映像或掛資料，沒有額外好處。單一 kernel 約 2.5 h，遠低於 12 h 上限。
`scripts/c5_build_kernel.py` 只寫 `kernel.py` 與 `kernel-metadata.json`（`is_private: true`、`enable_internet: false`、`enable_gpu: false`、`competition_sources: []`），**程式內沒有憑證**；token 只在作者手動執行 `kaggle kernels push` 時由 `~/.kaggle` 使用。測試檢查範本不含憑證字樣與 URL。

## 11. 開跑前需作者確認（寫好、未執行）

1. 同意本文件（含 §8 揭露、§9.3 偏離）後才凍結。
2. **ρ 門檻是否收緊**（§8 第 4 點 (i)）：預設不收緊（不為看過的數字改門檻）。
3. 凍結的外部時間戳（v2 §9 問題 2）：預設自記錄，照實揭露。
4. 是否要把 76 個指派中更多格納入 b1（v2 §9 末）：預設不。

確認後的指令（**尚未執行**，路徑相對專案根目錄）：

```bash
# 1. 凍結：寫 manifest（印出其 sha256 與雜訊池 digest），再手動 git commit + 附註 tag
python -I scripts/c5_freeze.py --confirmed-by-author
#    把印出的 sha256 記入 research/phase3/stage4/PROGRESS.md，然後 git add / commit / git tag -a c5-stage1-freeze
# 2. 建 kernel（寫 kernel.py 與 kernel-metadata.json，不推送）
python -I scripts/c5_build_kernel.py runs/c5_stage1_20261107/k --slug coast-c5-stage1 --manifest-sha <步驟 1 的 sha256>
# 3. 推送（私人、離線；使用 ~/.kaggle 的 token，檔案內沒有憑證）
kaggle kernels push -p runs/c5_stage1_20261107/k
kaggle kernels status YOUR_KAGGLE_USERNAME/coast-c5-stage1
kaggle kernels output YOUR_KAGGLE_USERNAME/coast-c5-stage1 -p runs/c5_stage1_20261107/out
# 4. 分析（機械判定；輸出 report.md 與 result.json）
python -I scripts/c5_analyze.py --formal runs/c5_stage1_20261107/out/c5_formal/results.jsonl --baseline runs/c5_stage1_20261107/out/c5_baseline/results.jsonl \
   --c2 runs/c2_formal_20261025/merged/results_formal.jsonl runs/c2_formal_20261025/merged/results_base.jsonl \
   --regress runs/c5_stage1_20261107/out/c5_regress/regress.json --out runs/c5_stage1_20261107/report.md --json runs/c5_stage1_20261107/result.json
```

測試指令（本機，已通過）：`python3 -m pytest -q -p no:cacheprovider -p no:metadata tests/test_c5_b1.py`（`-p no:metadata` 因為本機使用者 site 的 pytest-metadata 外掛有 `None.startswith` 的相容問題，與本專案無關）。

## 12. 風險與未知

| 項目 | 狀態 |
|---|---|
| Kaggle 牆鐘 2.5 h、核心小時 10.1 | 推論（本機實測 × C2 比值）|
| 故障格逐格耗時 | 沒量 |
| b1 基線覆蓋可能比 A 差而出現天花板 | 以自己基線配對；V3 檢查範圍 |
| ρ 的玩具值與試跑值差兩倍 | 已揭露；門檻是否收緊待作者 |
| 共用模擬器與初始化限制結論範圍 | 已在 §8 限定 |
| 真實資料上的第二濾波器 | 不在範圍 |
