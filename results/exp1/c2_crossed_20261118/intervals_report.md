# 論文 A：其餘以 drive 為叢集的區間，改用 drive 與種子雙向重抽重算（事後分析，2026-11-19）

本檔由 `scripts/c2_crossed_intervals.py` 產生；完整逐列數字在 `runs/c2_crossed_20261118/intervals.csv`（279 列）。只讀既有結果檔，沒有跑任何模擬，沒有修改任何既有檔案。這是補充檔 Section Q（Q.1，`scripts/c2_crossed_se.py`）的延伸，是事後分析。

## 0. 結論摘要

- 盤點到 **15 類**共 279 個區間或帶（含論文沒印區間、只印率的誤警率與基準 coverage；見第 1 節）。**每一類的原值都重現了**：凡論文有印區間的類別，重現值在論文印的位數全部相符（第 3 節）；沒有重現不了的類別。
- 雙向重抽的區間比原區間寬：Table B 的 Δ 區間寬度比 1.10 / 1.73 / 3.11（最小／中位／最大）；各族：delay 1.1 至 1.9、transposed／heading 1.1 至 1.2、bias drift 1.4 至 2.8、IMU gap 1.9 至 3.1、R scale 1.1 至 2.3、Q scale 1.3 至 1.7、lever／offset 1.3 至 2.6、colored R 1.6 至 2.5；詳見第 4 節。
- 第 3 點五項判讀（事實陳述，見第 5 節）：(i) 4 個 Δ 區間原本完全在 −0.10 的一側、現在跨過；(ii) +0.270 的區間仍不含 0；(iii) 2 個 detection power 區間原本完全在 0.4 的一側、現在跨過；(iv) Fig. 3 的帶變寬 1.28 至 2.62 倍；(v) 速度檢查頭條值的區間見第 5 節 (v)。

## 1. 盤點：論文 A 現行稿（draft_A_v9.md、supplement_A_v9.md）裡以 drive 為叢集的區間

正文只有一個印出的數值區間（4.3 節的 +0.270 [+0.162, +0.377]）和一組圖上的帶（Fig. 3）；其餘都在補充檔。下表的「個數」是 intervals.csv 裡該類的列數。

| 類別代號 | 內容與論文位置 | 個數 | 產生的腳本 | 輸入檔 |
|---|---|---|---|---|
| B_delta | 補充檔 Table B：38 水準的 Δ10、Δ30（76 個區間）；其中 lever／offset 的 24 個就是正文 Fig. 3 的帶 | 76 | scripts/c2_analyze.py（cell_rows）→ src/coast/c2_analysis.py 的 paired_delta、by_drive_mean、cluster_boot_ci；Fig. 3：paper_A/make_figs_A.py 從 report_auto.md 的文字讀區間（只有兩位小數） | runs/c2_formal_20261025/merged/results_formal.jsonl（setting cal） |
| power_pos_formal | Table B 的「NIS power」（38 水準）。論文只印點估計，沒有印區間；這 38 個區間在任何輸出檔都沒有，只能用 c2_analysis.paired_power 重算 | 38 | scripts/c2_analyze.py → c2_analysis.paired_power、calibrate_pairs | 同上 |
| F2_posthoc | 正文 4.3 節 +0.270 [+0.162, +0.377] 與「去掉大 lever arm 後 +0.000 到 +0.010」（posthoc.md 共 16 列，兩種 visible 組合）＋ formal report 6b 的全類別敏感度 +0.164 | 17 | scripts/c2_posthoc.py（不能 import：載入即寫檔；函式照抄）→ c2_analysis.f2_contrast / _boot_drives | runs/c2_formal_20261025/merged/results_formal.jsonl、posthoc/posthoc.md |
| M1_power | 補充檔 Table M1：10 個水準 × 5 欄（位置 NIS 雙側／單側、速度 NIS 雙側／單側、聯合 4-D 單側）= 50 個區間；Fig. 5 的速度單側欄來自同一批 | 50 | scripts/c2_velnis_analyze.py（power）、scripts/c2_velnis_redteam.py（單側）→ c2_detectors_lib.boot_ci | runs/c2_velnis_20261031/out/results.jsonl |
| M_threshold | 補充檔 Section M 紅隊段落：delay 0.5 s、gap 2 s 在固定門檻 0.93／0.98／1.20 與在 q90／q95／q97.5 的 power（12 個） | 12 | scripts/c2_velnis_redteam.py（v4 additions） | 同上 |
| M_logratio | 補充檔 Section M：log-ratio 單側規則（delay 0.5 s、gap 2 s、k = 6）（3 個） | 3 | scripts/c2_velnis_redteam.py | 同上 |
| M_further | 補充檔 Section M「Further cells」：transposed alignment、heading 90° 的速度單側 power（2 個） | 2 | scripts/c2_velnis_analyze.py | 同上 |
| FA_heldout | 補充檔 Section M 留出誤警率表（5 種規則 × 2 個方向 = 10 個）。論文只印率，沒有印區間 | 10 | scripts/c2_velnis_redteam.py（heldout FA） | 同上 |
| FA_splithalf | 補充檔 Section E／正文 3.2 節：位置 NIS 的 split-half 誤警率 0.041、0.059（單側、雙側）。論文只印率；Section E 文字寫「抽樣誤差約 0.02」 | 2 | scripts/c2_analyze.py（split-half）→ c2_analysis.pair_false_alarm_merged | runs/c2_formal_20261025/merged/*.jsonl |
| C_baseline_cov | Section C Table C1 的無錯基準 coverage。補充檔只印平均，沒有印區間；區間在 formal report 第 1 節（cal／cons／rstar × T = 10、30、60；另有 baseline-only 世界） | 12 | scripts/c2_analyze.py（pooled_cov） | runs/c2_formal_20261025/merged/*.jsonl、report_auto.md |
| C_unhealed | 補充檔 Table C3：未自癒比例（baseline、transposed alignment、heading 90°）3 個 | 3 | c2_analysis.unhealed_rate | results_formal.jsonl |
| I_resampler | 補充檔 Section I：integral 對 binned 重採樣器的 coverage 差，+0.007 [+0.001, +0.013]（T = 30）與 T = 10（2 個）；只有 3 個種子 | 2 | scripts/c2_supp_analyze.py（item 4） | runs/c2_supp_20261030/out/results_irr.jsonl |
| O_variant_delta | 補充檔 Table O3：第二濾波器變體的 Δ10、Δ30（13 水準 × 2 = 26 個） | 26 | src/coast/c5_analysis.py（descriptive）→ cluster_boot_ci | runs/c5_stage1_20261107/out/{c5_formal,c5_baseline}/results.jsonl |
| O_variant_minus_original | 補充檔 Table O3 最後一欄：變體 Δ30 減原濾波器 Δ30（13 個） | 13 | 同上 | 同上＋results_formal.jsonl |
| O_power_ub95 | 補充檔 Table O2：變體的位置 NIS power 與其單側 95% 上界 UB95（13 個假設） | 13 | src/coast/c5_analysis.py（upper95、boot_seed 20261106） | 同上 |

**找不到、或論文沒有印區間的地方（逐項檢查過）。** 補充檔 Section K（Table K1 與文字）、Section L、Section J、Section G、Section E 的門檻表都只印點估計，沒有 drive 叢集區間；Section M 以外的「power」沒有區間。因此任務單裡「Section B、E、L 有印出 power 區間」與「Section K 其他統計量的區間」在現行稿裡**找不到**；位置 NIS power 的區間只在 Table M1（位置 NIS 兩欄）與 Section M 文字出現。為了能回答第 5 節 (iii)，我另外用論文自己的函式 `paired_power` 算了 Table B 38 個水準的位置 NIS power 區間（類別 power_pos_formal；原區間不是論文印的，是函式重算的）。Section O 的 Table O2 另有各假設的 se 與 Holm p（drive 叢集檢定，Q.1 型），本分析沒有重做（見第 7 節）。

## 2. 方法

**(a) 重現原區間。** 直接呼叫專案內的原函式（`c2_analysis.paired_delta／by_drive_mean／cluster_boot_ci／paired_power／f2_contrast／unhealed_rate`、`c2_velnis_analyze.power`、`c2_detectors_lib.boot_ci`、`c5_analysis.analyze`），同樣的資料過濾（A3 分析集：17 drive × 種子 1000–1005 = 102 個世界）、同樣的 bootstrap 次數（2000）與亂數種子（各腳本原值：多數為 0，Table O2 為 20261106），再與論文印的字串在其位數逐位比對。不能直接 import 的腳本（`c2_posthoc.py` 載入就寫檔）把函式照抄。

**(b) 雙向重抽。** 把每個量寫成 17（drive）× 6（種子）的世界矩陣 M，量 = 矩陣的格平均（Δ：配對差；power：該世界配對統計量是否越過門檻的 0/1；F2 差：兩組 0/1 矩陣平均之差）。每次重抽：對 17 條 drive 與 6 個種子**各自獨立**做有放回抽樣，取兩者交叉出的全部 17 × 6 格，重算格平均。實作上用抽中次數向量 c_drive、c_seed：統計量 = c_driveᵀ M c_seed / (17 × 6)。其餘與原方法相同：2000 次、百分位法、95%（2.5% 與 97.5% 分位數）。亂數種子 0；另用 5 個不同種子重跑，端點最大差 0.029（intervals.csv 的 mc_max_endpoint_dev 欄），所以寬度比的蒙地卡羅誤差約在百分之幾的量級。

**(b1) 偵測器門檻沿用原值、不重新校正。** 所有 power 與誤警率都是「條件於原門檻」的區間：它反映 17 × 6 個評估世界的變異，不含門檻本身的估計誤差（Section M 自己的紅隊段落顯示門檻對 power 影響很大，例如 gap 2 s 在 0.93 與 1.20 之間 0.75 對 0.40）。

**(b2) 速度檢查（Table M1 與 Section M）的定義。** 門檻用 12 個無錯種子（1000–1011，含 baseline-only 世界 1006–1011）的 drive 內種子對差分位數校正，power 在 17 drive × 6 個故障種子（1000–1005）的 102 個世界上評估。雙向重抽只重抽**評估格**（17 drive × 6 個故障種子），門檻固定，不重抽校正用的種子。理由：任務要求門檻沿用；校正種子是否重抽的定義不唯一，而重抽它會同時改變門檻，變成另一種問題（門檻估計不確定度），不屬於本分析。

**(b3) 誤警率（Section M 的留出表、Section E 的 split-half）。** 論文只印率。誤警率的單位是 drive 內的「有序種子對」（a ≠ b，差 x_a − x_b 是否越過另一半種子定的門檻）。drive-only 區間：重抽 drive，每條 drive 的種子對等權（與 `D.boot_ci` 的方案一致）。雙向區間：再對**測試半邊的 6 個種子**重抽，種子對 (a, b) 的權重為 c_drive × c_a × c_b（只用不同原種子的配對，重複抽中的同一個種子不產生零差配對），分母為權重總和；沒有可用種子對的重抽（機率約 1e-4）丟掉。門檻固定。

**(b4) 單側上界 UB95（Table O2）。** 原法：對 drive 層級 power 重抽，取重抽平均的 95% 分位數。雙向版：同樣取格平均重抽的 95% 分位數。

**(b5) F2 差。** 差 = 「absorbed 組各水準的 0/1 矩陣平均」減「visible 組」（組內各水準等權，與 `f2_contrast` 的 cat_val 相同）；重抽的是這個差矩陣的格平均。腳本以 assert 確認格平均等於原函式的點估計。

**(c) 寬度比** = 雙向區間寬度 / 重現的原區間寬度。原寬度為 0（例如 power 在所有世界都是 0）時比值不定義，記為 NaN。intervals.csv 另有 width_ratio_samedraw（對「同一組 drive 抽樣、不重抽種子」的版本）；因為我的引擎與原函式用同一個亂數流，這一欄與原區間幾乎相同（最大差 2e-16），可當作引擎正確性的檢查。

**次要讀法（只用於 Δ 的跨線判讀）。** 對 Table B 的 76 個 Δ 另用 Q.1 的 ANOVA 交叉標準誤（`c2_crossed_se.anova／crossed`）算 t 區間：點估計 ± t(0.975, df = 5) × SE_cross（df = 5 是 Q.1 的保守選擇）。這個欄位（t5_lo、t5_hi、anova_se_cross）讓讀者看到 bootstrap 以外的第二種做法是否給同樣的跨線結論。

## 3. 重現情況

| 類別 | 列數 | 論文有印的值 | 在印出位數相符 | 備註 |
|---|---|---|---|---|
| B_delta | 76 | 76 | 76 / 76 |  |
| power_pos_formal | 38 | 0 | 0 / 0 | 論文沒印區間；點估計與 Table B 的 NIS power 欄相符（assert）。『原區間』是 paired_power 的輸出 |
| F2_posthoc | 17 | 17 | 17 / 17 | posthoc.md 的 16 列與 formal report 的 +0.164 敏感度；正文 +0.270 [+0.162, +0.377] 即第 1 列 |
| M1_power | 50 | 50 | 50 / 50 |  |
| M_threshold | 12 | 12 | 12 / 12 |  |
| M_logratio | 3 | 3 | 3 / 3 |  |
| M_further | 2 | 2 | 2 / 2 |  |
| FA_heldout | 10 | 10 | 10 / 10 | 點估計（率）與論文相符；論文沒印區間；『原區間』欄放的是 drive-only bootstrap（照 D.boot_ci 的方式） |
| FA_splithalf | 2 | 2 | 2 / 2 | 同上，點估計與 0.041／0.059 相符 |
| C_baseline_cov | 12 | 12 | 12 / 12 | 補充檔只印平均；表中的區間來自 formal report 第 1 節，也已相符 |
| C_unhealed | 3 | 3 | 3 / 3 |  |
| I_resampler | 2 | 2 | 2 / 2 | 只有 3 個種子 |
| O_variant_delta | 26 | 26 | 26 / 26 |  |
| O_variant_minus_original | 13 | 13 | 13 / 13 |  |
| O_power_ub95 | 13 | 13 | 13 / 13 | UB95 與 power 都與 Table O2 相符 |

所有論文有印值的類別都 100% 相符，沒有需要解釋的末位差。沒有「無法重現」的類別。比對的精度：Table B、O3 的點估計 3 位小數與區間端點 2 位小數；Table M1、紅隊文字的 2 位；posthoc 與 Section I 的 3 位。引擎自我檢查：我的重抽引擎在「只重抽 drive」的設定下，與原函式的區間端點最大差 5.6e-16（所有非誤警率類別；原函式與引擎用同一個亂數流與抽樣順序），所以雙向區間與原區間之間的差只來自種子的重抽。

## 4. 結果：寬度比

| 類別 | 列數 | 寬度比 最小／中位／最大 | 備註 |
|---|---|---|---|
| B_delta | 76 | 1.10 / 1.73 / 3.11 | 最大者：gap:4、coverage change Delta_10（T = 10），3.11 |
| power_pos_formal | 38 | 1.02 / 2.00 / 3.60 | 最大者：rscale:0.5、paired two-sided position-NIS detection power，3.60；原寬度為 0 的 27 列比值不定義 |
| F2_posthoc | 17 | 1.05 / 2.00 / 2.00 |  |
| M1_power | 50 | 1.00 / 1.38 / 7.89 | 最大者：gap:2、detection power, Joint 4-D 1-sided，7.89；原寬度為 0 的列不定義 |
| M_threshold | 12 | 1.02 / 1.20 / 6.46 | 最大者：gap:2、velocity NIS one-sided power at thr 1.20 (threshold 1.200)，6.46 |
| M_logratio | 3 | 1.05 / 2.63 / 2.64 | 最大者：gap:2、velocity NIS, log-ratio one-sided rule, power，2.64 |
| M_further | 2 | 1.11 / 1.12 / 1.14 |  |
| FA_heldout | 10 | 1.02 / 1.43 / 3.75 | 最大者：Position NIS, two-sided; A to B、held-out false-alarm rate (threshold from the other seed half, init window)，3.75 |
| FA_splithalf | 2 | 1.82 / 1.83 / 1.85 |  |
| C_baseline_cov | 12 | 1.18 / 1.31 / 1.56 | 最大者：base (cal)、fault-free coverage at T = 60 s, fault worlds, R setting cal（T = 60），1.56 |
| C_unhealed | 3 | 1.05 / 1.11 / 1.18 |  |
| I_resampler | 2 | 1.46 / 1.52 / 1.57 |  |
| O_variant_delta | 26 | 1.37 / 1.72 / 4.64 | 最大者：gap:2、second-filter variant, coverage change Delta_30（T = 30），4.64 |
| O_variant_minus_original | 13 | 1.28 / 1.69 / 2.20 | 最大者：qscale:0.3、variant Delta_30 minus original-filter Delta_30 (same worlds)（T = 30），2.20 |
| O_power_ub95 | 13 | n/a | 上界不是區間，見 crossed_over_original_bound 欄 |

### 4.1 頭條的量：新舊區間

原 = 重現的 drive 叢集區間；新 = 雙向重抽；比 = 寬度比。

| 量 | T | 點估計 | 原區間 | 新區間 | 比 |
|---|---|---|---|---|---|
| Δ，GNSS-IMU delay 0.3 s | 10 | -0.083 | [-0.11, -0.05] | [-0.13, -0.04] | 1.36 |
| Δ，GNSS-IMU delay 0.3 s | 30 | -0.056 | [-0.08, -0.03] | [-0.09, -0.02] | 1.36 |
| Δ，GNSS-IMU delay 0.5 s | 10 | -0.177 | [-0.23, -0.12] | [-0.23, -0.12] | 1.10 |
| Δ，GNSS-IMU delay 0.5 s | 30 | -0.151 | [-0.20, -0.11] | [-0.20, -0.10] | 1.16 |
| Δ，Bias drift k = 3 | 10 | -0.100 | [-0.13, -0.08] | [-0.14, -0.07] | 1.42 |
| Δ，Bias drift k = 3 | 30 | -0.245 | [-0.27, -0.22] | [-0.30, -0.20] | 2.25 |
| Δ，Bias drift k = 6 | 10 | -0.339 | [-0.36, -0.32] | [-0.39, -0.29] | 2.08 |
| Δ，Bias drift k = 6 | 30 | -0.618 | [-0.64, -0.60] | [-0.68, -0.56] | 2.76 |
| Δ，Bias drift k = 16 | 10 | -0.767 | [-0.79, -0.74] | [-0.82, -0.71] | 2.22 |
| Δ，Bias drift k = 16 | 30 | -0.875 | [-0.90, -0.85] | [-0.92, -0.83] | 1.81 |
| Δ，IMU gap 2 s | 10 | -0.155 | [-0.17, -0.14] | [-0.19, -0.12] | 1.93 |
| Δ，IMU gap 2 s | 30 | -0.246 | [-0.27, -0.22] | [-0.30, -0.19] | 2.07 |
| Δ，IMU gap 4 s | 10 | -0.306 | [-0.33, -0.28] | [-0.38, -0.24] | 3.11 |
| Δ，IMU gap 4 s | 30 | -0.423 | [-0.45, -0.40] | [-0.49, -0.35] | 2.97 |
| Δ，Q too small x0.3 | 10 | -0.517 | [-0.55, -0.49] | [-0.56, -0.46] | 1.71 |
| Δ，Q too small x0.3 | 30 | -0.657 | [-0.68, -0.63] | [-0.70, -0.61] | 1.70 |
| Δ，Q too small x0.1 | 10 | -0.799 | [-0.83, -0.76] | [-0.84, -0.74] | 1.44 |
| Δ，Q too small x0.1 | 30 | -0.881 | [-0.91, -0.85] | [-0.92, -0.83] | 1.54 |
| Δ，Constant offset 16 m | 10 | -0.882 | [-0.91, -0.85] | [-0.92, -0.83] | 1.42 |
| Δ，Constant offset 16 m | 30 | -0.034 | [-0.05, -0.02] | [-0.06, -0.01] | 1.94 |
| Δ，Lever arm 16 m | 10 | -0.872 | [-0.91, -0.83] | [-0.91, -0.82] | 1.28 |
| Δ，Lever arm 16 m | 30 | -0.043 | [-0.06, -0.02] | [-0.07, -0.02] | 1.47 |
| Δ，R too small x4 | 10 | -0.646 | [-0.67, -0.63] | [-0.69, -0.60] | 2.29 |
| Δ，R too small x4 | 30 | -0.442 | [-0.48, -0.40] | [-0.52, -0.38] | 1.75 |
| Δ，Transposed alignment | 10 | -0.076 | [-0.16, -0.01] | [-0.17, -0.01] | 1.17 |
| Δ，Transposed alignment | 30 | -0.102 | [-0.19, -0.03] | [-0.22, -0.02] | 1.16 |
| Δ，Heading error 90 deg | 10 | -0.124 | [-0.20, -0.06] | [-0.21, -0.06] | 1.12 |
| Δ，Heading error 90 deg | 30 | -0.147 | [-0.23, -0.08] | [-0.24, -0.07] | 1.11 |
| F2 差（註冊：lever 16 m + offset 16 m 對 bias drift k = 16 + IMU gap 4 s） | | +0.270 | [+0.162, +0.377] | [+0.157, +0.382] | 1.05 |
| F2 差（全類別敏感度，formal report 6b） | | +0.164 | [+0.113, +0.216] | [+0.108, +0.223] | 1.12 |

### 4.2 Table M1（速度檢查與位置 NIS 的 power）

| 水準 | Pos. NIS 2-sided | Pos. NIS 1-sided | Vel. NIS 2-sided | Vel. NIS 1-sided | Joint 4-D 1-sided |
|---|---|---|---|---|---|
| delay 0.3 s | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.03 [0.00, 0.07] → [0.00, 0.10] | 0.13 [0.02, 0.25] → [0.02, 0.27] | 0.04 [0.00, 0.10] → [0.00, 0.13] |
| delay 0.5 s | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.07 [0.00, 0.18] → [0.00, 0.20] | 0.60 [0.39, 0.79] → [0.39, 0.80] | 0.49 [0.28, 0.70] → [0.27, 0.71] |
| IMU gap 2 s | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.04 [0.00, 0.11] → [0.00, 0.12] | 0.70 [0.62, 0.76] → [0.45, 0.91] | 0.38 [0.34, 0.43] → [0.04, 0.74] |
| IMU gap 4 s | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.16 [0.06, 0.26] → [0.04, 0.31] | 0.99 [0.97, 1.00] → [0.94, 1.00] | 0.99 [0.97, 1.00] → [0.94, 1.00] |
| bias drift k=3 | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.02 [0.00, 0.05] → [0.00, 0.08] | 0.03 [0.00, 0.08] → [0.00, 0.10] | 0.01 [0.00, 0.03] → [0.00, 0.06] |
| bias drift k=6 | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.04 [0.00, 0.11] → [0.00, 0.12] | 0.41 [0.28, 0.54] → [0.22, 0.64] | 0.05 [0.00, 0.12] → [0.00, 0.14] |
| bias drift k=16 | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 1.00 [1.00, 1.00] → [1.00, 1.00] | 0.99 [0.97, 1.00] → [0.94, 1.00] | 0.99 [0.97, 1.00] → [0.94, 1.00] |
| offset 16 m | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] |
| lever arm 16 m | 0.54 [0.32, 0.75] → [0.31, 0.76] | 0.61 [0.38, 0.82] → [0.37, 0.82] | 0.02 [0.00, 0.05] → [0.00, 0.08] | 0.02 [0.00, 0.06] → [0.00, 0.09] | 0.49 [0.26, 0.72] → [0.27, 0.73] |
| Q x0.3 | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.00 [0.00, 0.00] → [0.00, 0.00] | 0.08 [0.00, 0.18] → [0.00, 0.21] | 0.98 [0.95, 1.00] → [0.92, 1.00] | 0.98 [0.95, 1.00] → [0.92, 1.00] |

### 4.3 誤警率

論文只印率。以下 drive-only 為照原方案的重抽，雙向為本分析（門檻固定，只重抽測試半邊的 drive 與 6 個種子）。

| 規則 | 率 | drive-only 區間 | 雙向區間 | 比 |
|---|---|---|---|---|
| Velocity NIS, one-sided; B to A | 0.055 | [0.012, 0.106] | [0.000, 0.120] | 1.27 |
| Velocity NIS, one-sided; A to B | 0.045 | [0.000, 0.118] | [0.000, 0.120] | 1.02 |
| Velocity NIS, two-sided; B to A | 0.039 | [0.000, 0.098] | [0.000, 0.139] | 1.42 |
| Velocity NIS, two-sided; A to B | 0.063 | [0.000, 0.169] | [0.000, 0.181] | 1.07 |
| Joint 4-D NIS, one-sided; B to A | 0.051 | [0.014, 0.094] | [0.000, 0.115] | 1.44 |
| Joint 4-D NIS, one-sided; A to B | 0.049 | [0.004, 0.118] | [0.000, 0.128] | 1.13 |
| Position NIS, one-sided; B to A | 0.071 | [0.041, 0.100] | [0.013, 0.141] | 2.17 |
| Position NIS, one-sided; A to B | 0.041 | [0.025, 0.057] | [0.000, 0.107] | 3.41 |
| Position NIS, two-sided; B to A | 0.063 | [0.027, 0.102] | [0.000, 0.157] | 2.11 |
| Position NIS, two-sided; A to B | 0.039 | [0.024, 0.055] | [0.000, 0.118] | 3.75 |
| Position NIS, one-sided (up and down tails merged) | 0.041 | [0.016, 0.069] | [0.000, 0.096] | 1.82 |
| Position NIS, two-sided | 0.059 | [0.020, 0.098] | [0.000, 0.145] | 1.85 |

### 4.4 Section C、I、O

| 量 | T | 點估計 | 原區間 | 新區間 | 比 |
|---|---|---|---|---|---|
| C_unhealed：base |  | +0.038 | [+0.002, +0.096] | [+0.002, +0.101] | 1.05 |
| C_unhealed：transpose:1 |  | +0.125 | [+0.050, +0.220] | [+0.045, +0.247] | 1.18 |
| C_unhealed：yaw90:1 |  | +0.206 | [+0.106, +0.334] | [+0.094, +0.348] | 1.11 |
| C_baseline_cov：base (cal) | 10 | +0.887 | [+0.856, +0.914] | [+0.842, +0.924] | 1.42 |
| C_baseline_cov：base (cal) | 30 | +0.923 | [+0.892, +0.947] | [+0.884, +0.956] | 1.32 |
| C_baseline_cov：base (cons) | 10 | +0.955 | [+0.925, +0.976] | [+0.915, +0.980] | 1.30 |
| C_baseline_cov：base (cons) | 30 | +0.950 | [+0.908, +0.977] | [+0.898, +0.983] | 1.22 |
| C_baseline_cov：base (rstar) | 10 | +0.851 | [+0.824, +0.873] | [+0.813, +0.883] | 1.40 |
| C_baseline_cov：base (rstar) | 30 | +0.904 | [+0.876, +0.926] | [+0.867, +0.936] | 1.39 |
| C_baseline_cov：base (cal, baseline-only worlds, seeds 1006-1011) | 10 | +0.874 | [+0.813, +0.914] | [+0.791, +0.920] | 1.28 |
| C_baseline_cov：base (cal, baseline-only worlds, seeds 1006-1011) | 30 | +0.909 | [+0.850, +0.947] | [+0.835, +0.952] | 1.22 |
| I_resampler：integral minus binned (irregular IMU, fault-free) | 10 | +0.001 | [-0.007, +0.010] | [-0.011, +0.013] | 1.46 |
| I_resampler：integral minus binned (irregular IMU, fault-free) | 30 | +0.007 | [+0.001, +0.013] | [-0.002, +0.017] | 1.57 |

第二濾波器（Section O，檢查本身已判無效）：Table O3 的 39 個區間（Δ10、Δ30、變體減原濾波器）寬度比 1.28 / 1.71 / 4.64；Table O2 的 UB95 在所有 13 個假設上都不小於原值（最大增幅 0.039）。逐列見 intervals.csv。

## 5. 判讀（只陳述新區間下「跨不跨界線」的事實，不下新結論）

**(i) Δ 與 −0.10。** Table B 的 76 個 Δ 區間中，原區間完全在 −0.10 下側 25 個、完全在上側 41 個、本來就跨過 10 個。雙向重抽後，**有 4 個原本完全在一側的區間跨過了 −0.10**：
- GNSS-IMU delay 0.5 s，T = 30 s：原 [-0.197, -0.107]（完全低於 −0.10）→ 新 [-0.204, -0.099]。
- Colored R, 15 s，T = 10 s：原 [-0.074, -0.019]（完全高於 −0.10）→ 新 [-0.115, +0.005]。
- R too small x1.5，T = 30 s：原 [-0.094, -0.042]（完全高於 −0.10）→ 新 [-0.105, -0.032]。
- IMU gap 1 s，T = 30 s：原 [-0.097, -0.061]（完全高於 −0.10）→ 新 [-0.118, -0.046]。
次要讀法（ANOVA 交叉 SE，t 分位 df = 5）給出同樣的 4 個：GNSS-IMU delay 0.5 s T = 30；Colored R, 15 s T = 10；R too small x1.5 T = 30；IMU gap 1 s T = 30。其他 72 個的跨線狀態兩種讀法下都沒變。 另：bias drift k = 3 的 Δ10 = −0.0999，原區間 [−0.13, −0.08] 本來就跨過 −0.10，不在上列。

**(ii) +0.270。** 原 [+0.162, +0.377]；雙向 [+0.157, +0.382]，寬度比 1.05，**仍不含 0**。（visible 組在所有 102 個世界的 power 都是 0，所以兩種 visible 組合給同一個結果。）全類別敏感度 +0.164：原 [+0.113, +0.216] → [+0.108, +0.223]，也不含 0。「去掉大 lever arm（只用 0.5 至 4 m）」的各列（點估計 +0.000 至 +0.010）：
- lever 0.5 m + offset 0.5 m (matched)：+0.000，原 [+0.000, +0.000] → 新 [+0.000, +0.000]
- lever 1 m + offset 1 m (matched)：+0.000，原 [+0.000, +0.000] → 新 [+0.000, +0.000]
- lever 2 m + offset 2 m (matched)：+0.000，原 [+0.000, +0.000] → 新 [+0.000, +0.000]
- lever 4 m + offset 4 m (matched)：+0.005，原 [+0.000, +0.015] → 新 [+0.000, +0.029]
- lever 0.5,1,2,4 m pooled + offset 0.5,1,2,4 m pooled：+0.001，原 [+0.000, +0.004] → 新 [+0.000, +0.007]
- lever 4 m only (no offset)：+0.010，原 [+0.000, +0.029] → 新 [+0.000, +0.059]
- lever 0.5,1,2,4 m pooled only (no offset)：+0.002，原 [+0.000, +0.007] → 新 [+0.000, +0.015]
這幾列的區間下端原本就是 0。lever 4 m 的 102 個世界中只有 1 個被偵測到（0.5、1、2 m 與 offset 的 power 全是 0），所以上端只取決於重抽時抽到那一個世界的機率，雙向重抽把上端放大（例如 lever 4 m only：+0.029 → +0.059）。

**(iii) detection power 與 0.4。** 檢查對象：位置 NIS power（Table B 38 個水準、Table M1 兩欄）、速度與聯合 power（Table M1）、Section M 的門檻變體、log-ratio 與 further cells，共 105 個區間，其中原本完全在 0.4 一側的 89 個。**雙向重抽後有 2 個原本完全在 0.4 一側的區間跨過 0.4**：
- power_pos_formal：Colored R, 15 s（paired two-sided position-NIS detection power）：原 [0.24, 0.39]（低於 0.4）→ 新 [0.15, 0.51]。
- M_logratio：Bias drift k = 6（velocity NIS, log-ratio one-sided rule, power）：原 [0.24, 0.39]（低於 0.4）→ 新 [0.12, 0.53]。
其餘沒變；包括 Table M1 的 lever 16 m 位置 NIS 雙側 0.54（原 [0.32, 0.75]，原本就跨過 0.4）。Table O2 的 UB95（invisible 的判準是 UB95 < 0.4）在 13 個假設上，除 bias drift k = 16（power 0.97）外最大是 0.22，沒有越過 0.4。

**(iv) Fig. 3 的帶。** Fig. 3 的帶是 Table B 中 lever 與 offset 各 6 個水準的 Δ10、Δ30 區間（24 條）。雙向重抽後寬度比 1.28 至 2.62（中位 1.70）。分開看：lever T = 10：1.28 至 2.46；lever T = 30：1.47 至 1.92；offset T = 10：1.31 至 1.99；offset T = 30：1.60 至 2.62。（圖本身用 report_auto.md 的兩位小數端點畫；此處的比值用未捨入的端點。）

**(v) 速度檢查頭條值（單側速度 NIS power；點估計 [原區間] → [雙向區間]）。**
- delay 0.5 s：0.60 [0.39, 0.79] → [0.39, 0.80]（比 1.02）
- IMU gap 2 s：0.70 [0.62, 0.76] → [0.45, 0.91]（比 3.13）
- bias drift k = 6：0.41 [0.28, 0.54] → [0.22, 0.64]（比 1.65）
- delay 0.3 s：0.13 [0.02, 0.25] → [0.02, 0.27]（比 1.08）
- IMU gap 4 s：0.99 [0.97, 1.00] → [0.94, 1.00]（比 2.00）
- bias drift k = 16：0.99 [0.97, 1.00] → [0.94, 1.00]（比 2.00）
- Q too small x0.3：0.98 [0.95, 1.00] → [0.92, 1.00]（比 1.60）
- bias drift k = 3：0.03 [0.00, 0.08] → [0.00, 0.10]（比 1.25）
- lever arm 16 m：0.02 [0.00, 0.06] → [0.00, 0.09]（比 1.50）
事實：delay 0.5 s（0.60）[0.39, 0.79] → [0.39, 0.80]，寬度比 1.02，新舊區間的下端都是 0.39，都跨過 0.4；IMU gap 2 s（0.70）[0.62, 0.76] → [0.45, 0.91]，寬度比 3.13，原本完全高於 0.4、新區間下端 0.45 仍高於 0.4；bias drift k = 6（0.41）[0.28, 0.54] → [0.22, 0.64]，新舊區間都跨過 0.4。
速度與聯合規則的誤警率：論文只印率（0.055、0.045 等）；新舊區間見 4.3 節，雙向區間的下端為 0、上端 0.115 至 0.181（條件於另一半種子校正出的門檻）。

## 6. 與 Q.1 的對照（雙向 bootstrap 與 ANOVA 交叉標準誤）

Q.1 的 32 個（水準, T）（F1 的 20 個加 Table 2 的其餘）：drive-only bootstrap 的 SE 是 ANOVA 叢集 SE 的 0.93 至 0.99 倍（重抽 17 條 drive 的 (n−1)/n 因子所致，預期約 0.97）；雙向 bootstrap 的 SE 是 ANOVA 交叉 SE 的 1.01 至 1.73 倍（中位 1.15）。F1 的 20 個假設上，雙向 bootstrap 的 SE 比（雙向／drive-only）為 1.09 至 3.05，Q.1 的 ANOVA 比為 0.95 至 2.76。兩者方向一致（在 32 個（水準, T）上，雙向 bootstrap 的 SE 與 ANOVA 交叉 SE 的相關係數 0.97），但 bootstrap 系統性地略寬。**推論**：對兩個因子獨立重抽會把 drive × 種子的殘差（交互作用與雜訊）算進去不只一次（交叉設計 bootstrap 的已知性質），再加上只有 6 個種子時 (n−1)/n 的小樣本偏差；所以雙向區間可能略偏寬，真實不確定度大約介於原區間與雙向區間之間，這一點沒有另外驗證。

## 7. 限制，以及沒做的

1. 只有 6 個種子（Section I 的一項只有 3 個）；對種子重抽很粗：重抽 6 個種子時，種子成分的變異被低估約 5/6，而殘差成分可能被高估（第 6 節，推論）。
2. 所有 power 與誤警率區間都條件於原門檻（不含門檻的估計誤差）；速度檢查的校正種子（1006–1011）與評估種子（1000–1005）沒有被重抽（第 2 節 b2）。門檻對分位數水準的敏感度見 Section M 紅隊段落（例如 delay 0.5 s 的 power 在 q90、q95、q97.5 為 0.86、0.60、0.05），不在本分析內。
3. 事後分析；沒有重跑模擬（沒有把 drive 混入種子的對照實驗），所以無法說在完全獨立的設計下種子成分有多大。
4. 沒做：(a) Table O2 的各假設 se 與 Holm p（Q.1 型檢定；第二濾波器的檢查已判無效）；(b) Section M 紅隊段落中「去掉 4 條重尾 drive 的 13 drive 子集」的 power（論文沒印區間）；(c) Section G 的 76 個分類穩定度（沒有區間，只有 cutoff 敏感度）；(d) 論文正文以外未印的 drive 叢集區間（formal report 的其他 R 設定下的 Δ 區間、7 節變異成分表）；(e) 門檻本身的重新校正。
5. 論文沒有印區間的 38 個位置 NIS power、10 個留出誤警率、2 個 split-half 誤警率與 Table C1 的基準 coverage，在此只提供「原方法」與「雙向」的對照值，這些原區間是我用原函式重算，不是論文印的。
6. drive 與種子的交叉格並非獨立的世界：同一個種子下，17 條 drive 的 donor 日期只有 7 至 8 種（Q.1），horizontal GNSS 噪聲只部分共用；雙向重抽把種子當成與 drive 無關的獨立因子，是近似。

