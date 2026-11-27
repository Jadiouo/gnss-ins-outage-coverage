#!/usr/bin/env python
"""Post-hoc analysis (2026-11-18): seeds as a crossed factor in the C2 formal run.

Background: the simulator draws the IMU noise from the seed alone (src/coast/synth.py:111-117), so the same seed gives the same
accelerometer bias / random walk on every drive.  The F1 statistics treat the 17 drives as independent clusters and average the 6 seeds
inside a drive; that SE omits a seed component shared by all drives.  This script
  (a) reproduces the F1 table of the original report (mean, drive-cluster SE, one-sided t test, Holm) and stops if it does not match,
  (b) fits a drive x seed two-way ANOVA (no replication) to the 17 x 6 matrix of paired differences,
  (c) computes the crossed-design SE of the grand mean, SE_cross = sqrt(max(MS_drive + MS_seed - MS_res, 0) / (17*6)),
  (d) redoes the one-sided test with Satterthwaite df and with the conservative df = 5, each with Holm over 20,
  (e) reports the same quantities for the 12 levels of Table 2 at T = 10 and 30.
Reads only runs/c2_formal_20261025/merged/results_formal.jsonl and the F1 table of runs/c2_formal_20261025/report.md.
Writes only runs/c2_crossed_20261118/{crossed_se.csv, report.md}.  No simulation is run.

Usage: .venv/bin/python scripts/c2_crossed_se.py
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "runs/c2_formal_20261025/merged/results_formal.jsonl"
ORIG = ROOT / "runs/c2_formal_20261025/report.md"
OUT = ROOT / "runs/c2_crossed_20261118"
DROP = 0.10          # H0: mean >= -0.10 (bound not broken)
ALPHA = 0.05
TS = (10, 30)
F1_TOP = ["delay:0.5", "lever:16", "offset:16", "colorR:120", "qscale:10", "rscale:4", "biasdrift:16", "gap:4", "transpose:1", "yaw90:1"]   # report order
TABLE2 = ["delay:0.3", "delay:0.5", "biasdrift:3", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.3", "qscale:0.1",
          "offset:16", "lever:16", "rscale:4"]
PAPER_NAME = {"delay:0.3": "GNSS-IMU delay 0.3 s", "delay:0.5": "GNSS-IMU delay 0.5 s", "biasdrift:3": "Bias drift k = 3",
              "biasdrift:6": "Bias drift k = 6", "biasdrift:16": "Bias drift k = 16", "gap:2": "IMU gap 2 s", "gap:4": "IMU gap 4 s",
              "qscale:0.3": "Q too small x0.3", "qscale:0.1": "Q too small x0.1", "qscale:10": "Q too large x10",
              "offset:16": "Constant offset 16 m", "lever:16": "Lever arm 16 m", "rscale:4": "R too small x4",
              "colorR:120": "Colored R (tau = 120 s)", "transpose:1": "Transposed alignment", "yaw90:1": "Heading error 90 deg"}


def load():
    cells = {}
    for line in open(RES):
        if not line.strip():
            continue
        r = json.loads(line)
        if r["setting"] != "cal" or r["gate"] is not True or r.get("failed"):
            continue
        cells[(r["label"], r["drive"], r["seed"])] = r["cov"]
    drives = sorted({k[1] for k in cells})
    seeds = sorted({k[2] for k in cells})
    return cells, drives, seeds


def diff_matrix(cells, drives, seeds, label, T):
    D = np.empty((len(drives), len(seeds)))
    for i, d in enumerate(drives):
        for j, s in enumerate(seeds):
            D[i, j] = cells[(label, d, s)][str(T)] - cells[("base", d, s)][str(T)]
    return D


def holm(p, alpha=ALPHA):
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for i, j in enumerate(order):
        run = max(run, min(1.0, (m - i) * p[j]))
        adj[j] = run
    return adj, adj <= alpha


def cluster_test(D):
    """Original analysis: t test on the 17 drive means (df = 16)."""
    dm = D.mean(1)
    n = len(dm)
    mean = float(dm.mean())
    se = float(dm.std(ddof=1) / np.sqrt(n))
    t = (mean + DROP) / se
    return mean, se, t, float(stats.t.cdf(t, n - 1))


def anova(D):
    a, b = D.shape                                  # a drives, b seeds
    m = D.mean()
    dm, sm = D.mean(1), D.mean(0)
    ssd = b * ((dm - m) ** 2).sum()
    sss = a * ((sm - m) ** 2).sum()
    sse = ((D - dm[:, None] - sm[None, :] + m) ** 2).sum()
    msd, mss, mse = ssd / (a - 1), sss / (b - 1), sse / ((a - 1) * (b - 1))
    F = mss / mse if mse > 0 else np.inf
    p_seed = float(stats.f.sf(F, b - 1, (a - 1) * (b - 1)))
    F_d = msd / mse if mse > 0 else np.inf
    return dict(msd=msd, mss=mss, mse=mse, F_seed=F, p_seed=p_seed, F_drive=F_d, df=(a - 1, b - 1, (a - 1) * (b - 1)),
                var_drive=max((msd - mse) / b, 0.0), var_seed=max((mss - mse) / a, 0.0), var_res=mse)


def crossed(D, A):
    a, b = D.shape
    L = A["msd"] + A["mss"] - A["mse"]              # = a*b * Var(grand mean) under the crossed random-effects model
    se = float(np.sqrt(max(L, 0.0) / (a * b)))
    # Satterthwaite df of the linear combination MS_d + MS_s - MS_e
    comps = np.array([A["msd"], A["mss"], -A["mse"]])
    dfs = np.array(A["df"], float)
    df_sat = float(L ** 2 / (comps ** 2 / dfs).sum()) if L > 0 else float("nan")
    return L, se, df_sat


def one_sided(mean, se, df):
    if not np.isfinite(se) or se <= 0 or not np.isfinite(df):
        return float("nan"), float("nan")
    t = (mean + DROP) / se
    return float(t), float(stats.t.cdf(t, df))


def parse_original():
    """F1 table of the original report: {(label, T): (mean, se, t, p, holm, reject)} as printed (rounded)."""
    out = {}
    on = False
    for line in open(ORIG):
        if line.startswith("## 6. Pre-registered co-primary family F1"):
            on = True
            continue
        if on and line.startswith("## "):
            break
        if on and line.startswith("| ") and "(n=" in line:
            c = [x.strip() for x in line.strip().strip("|").split("|")]
            lb = c[0].split(" (n=")[0]
            out[(lb, int(c[1]))] = (float(c[2]), float(c[3]), float(c[4]), float(c[5]), float(c[6]), c[7] == "YES")
    return out


def fmt_p(p):
    return "<0.0001" if p < 1e-4 else f"{p:.4f}"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cells, drives, seeds = load()
    assert len(drives) == 17 and len(seeds) == 6, (len(drives), len(seeds))
    labels = sorted({k[0] for k in cells})
    for lb in labels:
        for d in drives:
            for s in seeds:
                assert (lb, d, s) in cells, ("missing", lb, d, s)

    # ---------------------------------------------------------------- (a) reproduce F1
    f1_keys = [(lb, T) for T in TS for lb in F1_TOP]                 # same order as the original report: T=10 block, then T=30
    rows = {}
    for lb in set(F1_TOP) | set(TABLE2):
        for T in TS:
            D = diff_matrix(cells, drives, seeds, lb, T)
            mean, se, t, p = cluster_test(D)
            A = anova(D)
            L, se_x, df_sat = crossed(D, A)
            rows[(lb, T)] = dict(label=lb, T=T, mean=mean, se_cl=se, t_cl=t, p_cl=p, A=A, L=L, se_x=se_x, df_sat=df_sat,
                                 ratio=se_x / se if se > 0 else float("nan"), D=D)
    p_cl = [rows[k]["p_cl"] for k in f1_keys]
    adj_cl, rej_cl = holm(p_cl)
    orig = parse_original()
    assert len(orig) == 20, f"could not parse 20 rows of the original F1 table, got {len(orig)}"
    mism = []
    for k, aj, rj in zip(f1_keys, adj_cl, rej_cl):
        r = rows[k]
        o = orig[k]
        mine = (round(r["mean"], 3), round(r["se_cl"], 3), round(r["t_cl"], 2), round(r["p_cl"], 4), round(float(aj), 4), bool(rj))
        if any(abs(a - b) > 1e-9 for a, b in zip(mine[:5], o[:5])) or mine[5] != o[5]:
            mism.append((k, mine, o))
        r["holm_cl"], r["rej_cl"] = float(aj), bool(rj)
    if mism:
        print("MISMATCH with original report; stopping.")
        for m in mism:
            print(m)
        sys.exit(1)
    print("(a) original F1 table reproduced: 20/20 rows match (mean, se, t, p, Holm p, reject).")

    # ---------------------------------------------------------------- (d) crossed tests, Holm over 20
    for tag, getdf in (("sat", lambda r: r["df_sat"]), ("df5", lambda r: 5.0)):
        ps = []
        for k in f1_keys:
            r = rows[k]
            t, p = one_sided(r["mean"], r["se_x"], getdf(r))
            r["t_" + tag], r["p_" + tag] = t, p
            ps.append(1.0 if not np.isfinite(p) else p)
        adj, rej = holm(ps)
        for k, aj, rj in zip(f1_keys, adj, rej):
            rows[k]["holm_" + tag], rows[k]["rej_" + tag] = float(aj), bool(rj)
    for k, r in rows.items():                                           # Table 2 rows outside F1 (no Holm there): raw p only
        if k not in f1_keys:
            for tag, df in (("sat", r["df_sat"]), ("df5", 5.0)):
                r["t_" + tag], r["p_" + tag] = one_sided(r["mean"], r["se_x"], df)

    # ---------------------------------------------------------------- CSV
    cols = ["set", "label", "paper_name", "T", "n_drive", "n_seed", "mean", "se_cluster", "t_cluster", "p_cluster", "holm_cluster", "reject_cluster",
            "MS_drive", "MS_seed", "MS_res", "F_seed", "p_seed", "var_drive", "var_seed", "var_res",
            "se_cross", "ratio_cross_over_cluster", "df_satterthwaite",
            "t_sat", "p_sat", "holm_sat", "reject_sat", "t_df5", "p_df5", "holm_df5", "reject_df5"]
    out_rows = []

    def mk(setname, k):
        r = rows[k]
        A = r["A"]
        in_f1 = k in f1_keys
        g = lambda key: r.get(key, "") if in_f1 else ""
        return {"set": setname, "label": r["label"], "paper_name": PAPER_NAME[r["label"]], "T": r["T"], "n_drive": 17, "n_seed": 6,
                "mean": r["mean"], "se_cluster": r["se_cl"], "t_cluster": r["t_cl"], "p_cluster": r["p_cl"],
                "holm_cluster": g("holm_cl"), "reject_cluster": g("rej_cl"),
                "MS_drive": A["msd"], "MS_seed": A["mss"], "MS_res": A["mse"], "F_seed": A["F_seed"], "p_seed": A["p_seed"],
                "var_drive": A["var_drive"], "var_seed": A["var_seed"], "var_res": A["var_res"],
                "se_cross": r["se_x"], "ratio_cross_over_cluster": r["ratio"], "df_satterthwaite": r["df_sat"],
                "t_sat": r["t_sat"], "p_sat": r["p_sat"], "holm_sat": g("holm_sat"), "reject_sat": g("rej_sat"),
                "t_df5": r["t_df5"], "p_df5": r["p_df5"], "holm_df5": g("holm_df5"), "reject_df5": g("rej_df5")}

    for k in f1_keys:
        out_rows.append(mk("F1", k))
    for T in TS:
        for lb in TABLE2:
            out_rows.append(mk("Table2", (lb, T)))
    with open(OUT / "crossed_se.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in out_rows:
            w.writerow({c: (repr(float(v)) if isinstance(v, (float, np.floating)) else v) for c, v in r.items()})

    write_report(rows, f1_keys, orig)

    # ---------------------------------------------------------------- console summary
    rc = {k for k in f1_keys if rows[k]["rej_cl"]}
    rs = {k for k in f1_keys if rows[k]["rej_sat"]}
    r5 = {k for k in f1_keys if rows[k]["rej_df5"]}
    print("reject sets: original", len(rc), "| Satterthwaite", len(rs), "| df=5", len(r5))
    print("changed (sat):", sorted(rc ^ rs), " changed (df5):", sorted(rc ^ r5))
    rt = sorted(((rows[k]["ratio"], k) for k in rows), reverse=True)
    print("largest ratios:", [(round(a, 2), k) for a, k in rt[:8]])
    print("smallest ratios:", [(round(a, 2), k) for a, k in rt[-5:]])


def write_report(rows, f1_keys, orig):
    rc = [k for k in f1_keys if rows[k]["rej_cl"]]
    rs = [k for k in f1_keys if rows[k]["rej_sat"]]
    r5 = [k for k in f1_keys if rows[k]["rej_df5"]]
    ch_s = [k for k in f1_keys if rows[k]["rej_cl"] != rows[k]["rej_sat"]]
    ch_5 = [k for k in f1_keys if rows[k]["rej_cl"] != rows[k]["rej_df5"]]
    name = lambda k: f"{k[0]} T={k[1]}"
    yn = lambda b: "拒絕" if b else "未拒絕"
    L = ["# C2 正式實驗：種子作為交叉因子的事後重算（2026-11-18）", "",
         "本檔由 `scripts/c2_crossed_se.py` 產生；資料為 `runs/c2_formal_20261025/merged/results_formal.jsonl`（只讀）。沒有重跑任何模擬。", "",
         "## 0. 同一個種子跨 drive 共用了什麼（讀程式碼確認）", "",
         "依據：`src/coast/synth.py`、`src/coast/c2.py` 的程式碼；窗口長度、donor 重疊由 `scripts/c2_seed_share_check.py` 讀既有資料算出"
         "（輸出 `runs/c2_crossed_20261118/seed_share_check.txt`，未跑任何模擬）。『完全相同』指亂數序列逐值相同，不代表對 Δ 的影響相同"
         "（軌跡、mount、donor 不同，同一組噪聲經不同軌跡後作用不同）。", "",
         "| 成分 | 亂數來源（檔案:行號） | 跨 drive（同種子） |",
         "|---|---|---|",
         "| 加速度計初始零偏 ba0（3 軸）| `synth.py:106` `default_rng(seed)`；`:120` 第一個抽樣 | **完全相同** |",
         "| 加速度計零偏隨機漫步 | `synth.py:120` `standard_normal((n,3))` | **完全相同**（見下：17 條 drive 的 n 全是 300000） |",
         "| 陀螺儀初始零偏 bg0、漫步 | `synth.py:121`（接在加速度計漫步之後，抽樣位置只取決於 n） | **完全相同**（因 n 相同；稽核 v1 用不同長度的合成軌跡，所以曾得到 bg0 不同） |",
         "| 加速度計、陀螺儀白噪聲 | `synth.py:122-123` | **完全相同**（同上） |",
         "| 零偏的機體座標到載體座標 | `c2.py:183` `resolve_mount(\"asym\", f\"{drv}/{ph}/{seed}\")` → `synth.py:93-98`，由 drive／手機／種子的 crc32 決定 general 或 cupholder | **不同**（因此同一組機體座標零偏，作用在各 drive 的方向不同；general 的安裝角是固定常數） |",
         "| 軌跡（真值、比力、航向） | 由各 drive 的 SPAN 軌跡決定（`c2.py:148-152`） | 不同 |",
         "| GNSS 水平位置噪聲 w.boot | `c2.py:189` `default_rng([seed, 7001])`；`:191` donor = `dates[(crc32(drv)+seed) % len(dates)]`；`:198` `block_bootstrap`（`c2.py:122-128`） | **部分相同**：區塊的（序列編號, 起點）抽樣序列相同，但從各 drive 的 donor 日期池取資料。同種子下 17 條 drive 只有 7–8 個不同 donor 日期，同 donor 的 drive 之間 w.boot 完全相同；不同 donor 則取到不同的資料 |",
         "| GNSS 高度噪聲 w.zn、速度噪聲 w.vn | `c2.py:199-200`（接在 block_bootstrap 之後；`vel_noise` 在 `c2.py:131-136`） | **推論：幾乎完全相同**。只要每個區塊都消耗同樣次數的亂數（donor 序列長度 ≥ 30 且 GNSS 筆數相同 = 1488），後續抽樣位置就與 donor 無關；numpy 小測試確認此機制，donor 序列若有短於 30 筆者則可能偏離（未檢查）|",
         "| IMU gap 起點 | `c2.py:209` `default_rng([w.seed, 7003])`，指數間隔從 `tr[\"t0\"] + GAP_FIRST` 起算 | **相對於窗口起點的時間完全相同**（絕對時間因各 drive 起點不同而不同；停止條件取決於窗口長度，全為 1500 s） |",
         "| biasdrift 相位 | `c2.py:224-225` `default_rng([w.seed, 7002])`，`uniform(0, 2π, 3)` 兩次 | **完全相同**（與 n 無關） |",
         "| colored R 的 Gauss-Markov 噪聲 | `c2.py:247-248` `default_rng([w.seed, 7004])`，再乘上該世界 w.boot 的標準差 | 抽樣序列相同（GNSS 筆數皆 1488），尺度隨 w.boot 而略異 → **幾乎相同** |",
         "| donor 日期 | `c2.py:191`（balanced 規則，由 drive 與種子決定） | **不同**（隨 drive 的 crc32 變動，不是只由種子決定） |", "",
         "**補充發現（比稽核 H1 更強）。** 17 條 drive 的分析窗口長度全是 1500 s（`c2.py:151` 的 `t0 + tend` 上限），所以 `synth_imu` 的樣本數 n 在 17 條 drive 上同為 300000，"
         "GNSS 取樣數同為 1488（`seed_share_check.txt`）。因此 `synth_imu` 的整條亂數流，包含陀螺儀零偏與全部白噪聲，在同一種子下跨 drive 逐值相同；"
         "稽核 H1 只確認了加速度計零偏與漫步的前綴。以上對窗口長度的重建依賴『`make_world` 用的 t0、t1 與我依 `load_truth_span` 公式重算的一致』，是讀程式後的推論，"
         "沒有跑 `make_world`。", "",
         "## 1. 方法", "",
         "**資料與配對差。** 取 setting == \"cal\"、gate == True 的 run。每個（drive, seed）世界有一個無錯基準（label == \"base\"）與各故障 run。"
         "配對差 D[i, j] = 故障 run 的 cov[T] − 同一（drive i, seed j）基準的 cov[T]。17 條 drive × 6 個種子（1000–1005），共 102 個世界，矩陣完整、無缺值。", "",
         "**(a) 原分析（drive 叢集）。** 對每個 drive 取 6 個種子的平均 d_i，總平均 = mean(d_i)，SE = sd(d_i)/√17，"
         "t = (mean + 0.10)/SE，單邊 p = P(T_16 ≤ t)（H0：mean ≥ −0.10；H1：mean < −0.10）。20 個假設（10 個故障類別的最高水準 × T ∈ {10, 30}）做 Holm 校正，α = 0.05。", "",
         "**(b) 雙因子變異分析（無重複）。** 對 17×6 矩陣：MS_drive（自由度 16）、MS_seed（自由度 5）、MS_res（自由度 80）；種子主效應 F = MS_seed/MS_res，F(5, 80)。", "",
         "**(c) 交叉設計下總平均的 SE。** 模型 D_ij = μ + a_i + b_j + e_ij（drive、種子、殘差皆為隨機）。"
         "E[MS_drive] = σ²_e + 6σ²_drive，E[MS_seed] = σ²_e + 17σ²_seed，E[MS_res] = σ²_e，所以 "
         "Var(總平均) = σ²_drive/17 + σ²_seed/6 + σ²_e/102 = (MS_drive + MS_seed − MS_res)/(17×6)。"
         "SE_cross = sqrt(max(MS_drive + MS_seed − MS_res, 0)/102)。比值 = SE_cross / SE_drive 叢集。", "",
         "**(d) 重做單邊檢定。** t = (mean + 0.10)/SE_cross。兩種自由度：(i) Satterthwaite 近似，"
         "df = (MS_d + MS_s − MS_e)² / [MS_d²/16 + MS_s²/5 + MS_e²/80]（線性組合含負係數，這是近似；組合為負時此式不適用，見下）；"
         "(ii) 保守版 df = 5（種子數減一，若種子是唯一的獨立叢集）。各自對 20 個假設做 Holm 校正，α = 0.05。", "",
         "**驗證。** 腳本先重算 (a) 並與 `runs/c2_formal_20261025/report.md` §6 逐列比對（mean、SE 到小數三位，t 兩位，p 與 Holm p 四位，reject 旗標）。"
         "20 列全部相符才往下做（不符會中止）。本次結果：**20/20 列相符**。", "",
         "## 2. 結果：20 個假設（主要檢定族 F1）", "",
         "mean = 配對差總平均；SE_c = drive 叢集 SE；SE_x = 交叉 SE；比 = SE_x/SE_c；原 = 原報告決定；Sat = Satterthwaite df；df5 = 保守 df=5。", "",
         "| 假設 | T | mean | SE_c | SE_x | 比 | Sat df | p 原 | Holm 原 | 原 | Holm Sat | Sat | Holm df5 | df5 |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k in f1_keys:
        r = rows[k]
        L.append(f"| {r['label']} | {r['T']} | {r['mean']:+.3f} | {r['se_cl']:.3f} | {r['se_x']:.3f} | {r['ratio']:.2f} | {r['df_sat']:.1f} | "
                 f"{fmt_p(r['p_cl'])} | {fmt_p(r['holm_cl'])} | {yn(r['rej_cl'])} | {fmt_p(r['holm_sat'])} | {yn(r['rej_sat'])} | {fmt_p(r['holm_df5'])} | {yn(r['rej_df5'])} |")
    L += ["", f"- 原報告拒絕集合（{len(rc)} 個）：{'、'.join(name(k) for k in rc)}。",
          f"- Satterthwaite 版拒絕集合（{len(rs)} 個）：{'、'.join(name(k) for k in rs)}。決定改變的假設：{'、'.join(name(k) for k in ch_s) if ch_s else '無'}。",
          f"- 保守 df=5 版拒絕集合（{len(r5)} 個）：{'、'.join(name(k) for k in r5)}。決定改變的假設：{'、'.join(name(k) for k in ch_5) if ch_5 else '無'}。", ""]
    # ANOVA table
    L += ["### 2.1 變異分析（20 個假設）", "",
          "| 假設 | T | MS_drive | MS_seed | MS_res | F(種子) | p(種子) | σ²_seed | σ²_drive | 組合 MS_d+MS_s−MS_e |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k in f1_keys:
        r = rows[k]; A = r["A"]
        L.append(f"| {r['label']} | {r['T']} | {A['msd']:.5f} | {A['mss']:.5f} | {A['mse']:.5f} | {A['F_seed']:.2f} | {fmt_p(A['p_seed'])} | "
                 f"{A['var_seed']:.5f} | {A['var_drive']:.5f} | {r['L']:.5f} |")
    nonpos = [k for k in rows if rows[k]["L"] <= 0]
    L += ["", f"組合 MS_d + MS_s − MS_e ≤ 0 的格數：{len(nonpos)}。", ""]
    # Table 2
    T2 = [(lb, T) for T in TS for lb in TABLE2]
    L += ["## 3. 論文 Table 2 的 12 個水準（T = 10 與 30）", "",
          "這些水準不全在 F1 內（F1 只含每類最高水準）；此處只報告 mean 與兩種 SE，不做新檢定。", "",
          "| 水準（label） | T | mean | SE_c | SE_x | 比 | F(種子) | p(種子) |", "|---|---|---|---|---|---|---|---|"]
    for k in T2:
        r = rows[k]
        L.append(f"| {PAPER_NAME[r['label']]}（{r['label']}） | {r['T']} | {r['mean']:+.3f} | {r['se_cl']:.3f} | {r['se_x']:.3f} | {r['ratio']:.2f} | {r['A']['F_seed']:.2f} | {fmt_p(r['A']['p_seed'])} |")
    allr = sorted(((rows[k]["ratio"], k) for k in set(f1_keys) | set(T2)), reverse=True)
    L += ["", "比值最大的 5 格：" + "；".join(f"{k[0]} T={k[1]}（{v:.2f}）" for v, k in allr[:5]) + "。",
          "比值最小的 3 格：" + "；".join(f"{k[0]} T={k[1]}（{v:.2f}）" for v, k in allr[-3:]) + "。", ""]
    L += ["## 4. 限制", "",
          "1. **只有 6 個種子。** 種子方向的自由度只有 5，σ²_seed 與 MS_seed 估得很粗；SE_cross 在沒有種子效應的格子裡只是 MS_drive 與雜訊的組合，波動大。"
          
          "2. **模型假設。** 加性雙因子、無 drive × seed 交互作用項（殘差把交互作用與純雜訊混在一起），drive 與種子都視為隨機樣本。"
          "實際上 17 條 drive 是固定的一批軌跡；把 drive 當隨機是沿用原分析的叢集觀點。",
          "3. **Satterthwaite 近似。** 線性組合含負係數（−MS_res），近似品質比全正係數的情形差，df 可能偏離真實值；因此另報告 df = 5 的保守版。df = 5 是否真的保守，取決於種子是否為唯一的獨立叢集，這點也是模型假設。",
          "4. **種子主效應是總效果，不是逐項拆分。** 同一種子共用的是整條亂數流（§0），但經過各 drive 不同的軌跡、mount 與 donor 後，對 Δ 的作用大小不同；"
          "變異分析只量到『各 drive 共同的種子效應』的總和。GNSS 水平噪聲在 donor 不同時並不相同（§0），所以並非所有成分都完全共用。",
          "4b. **與稽核 v9 的小差異。** 稽核 v9 的交叉 SE 先把各變異成分（σ²_drive、σ²_seed）截尾為 0 再合併；本分析依指定公式直接用 (MS_drive + MS_seed − MS_res)，不截成分。"
          "當 MS_drive < MS_res（σ²_drive 的估計為負）時，本分析的 SE 略小（例如 gap:4 T=10：本分析 0.031，截尾版約 0.033）。結論不受影響。",
          "5. **事後分析。** 這是在原報告與論文定稿後，由程式碼稽核引出的更正，不屬於預先登記的分析；沒有重跑模擬，所以沒有做 drive 混入種子的對照實驗。",
          "6. **Holm 的 p 用單邊 t 近似。** 與原分析一致，沒有針對 17×6 的配對差分布做常態檢查。", ""]
    (OUT / "report.md").write_text("\n".join(L))


if __name__ == "__main__":
    main()
