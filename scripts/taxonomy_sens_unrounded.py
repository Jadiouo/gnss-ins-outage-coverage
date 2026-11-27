#!/usr/bin/env python
"""Redo the 18-setting cut-off sensitivity of the Section 5.3 classification with UNROUNDED inputs (post hoc, 2026-11-18).

Why: scripts/taxonomy_sensitivity.py reads the coverage changes from the printed table of runs/c2_formal_20261025/report_auto.md (3 decimals) and the
detection power from runs/c2_detectors_20261031/tables/power_all.csv (4 decimals), then classifies.  Rounding made bias drift k=3 at T=10 s
(unrounded -0.09992) harmful (-0.100 <= -0.10).  Here the inputs are recomputed at full precision:
  delta : drive-clustered mean of the paired coverage differences (fault cov[T] - same-(drive, seed) baseline cov[T]) from
          runs/c2_formal_20261025/merged/results_formal.jsonl (setting == "cal", gate == True), same estimator as c2_analysis.paired_delta + by_drive_mean
  power : paired two-sided position-NIS detection power from runs/c2_detectors_20261031/out/results.jsonl, using the functions of
          scripts/c2_detectors_analyze.py (pooled seed-pair thresholds; within-donor thresholds) without the bootstrap CI
The classification itself is the unchanged taxonomy_sensitivity.classify / stability / build.  Reads only; writes only runs/taxonomy_sens_20261118/.
Run: .venv/bin/python -I scripts/taxonomy_sens_unrounded.py
"""
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))
import numpy as np

import taxonomy_sensitivity as ts          # unchanged: classify(), stability(), build(), settings()
import taxonomy_table as tt                # unchanged: parse_cal_table() gives the cell list and the printed (rounded) deltas
import c2_detectors_analyze as DA          # unchanged: load(), thresholds(), donor_thresholds(), deltas()
import c2_detectors_lib as D
import c2_supp_lib as S

RES = ROOT / "runs/c2_formal_20261025/merged/results_formal.jsonl"
OLD = ROOT / "runs/taxonomy_sens_20261031"
OUT = ROOT / "runs/taxonomy_sens_20261118"
DET_OUT = ROOT / "runs/c2_detectors_20261031/out"
POWER_CSV = ROOT / "runs/c2_detectors_20261031/tables/power_all.csv"
MAIN = (-0.10, 0.4, "pooled")               # main setting of the paper (harm -0.10, visibility 0.4, pooled threshold)


def unrounded_deltas(cells_needed):
    cov = {}
    for line in open(RES):
        r = json.loads(line)
        if r["setting"] == "cal" and r["gate"] is True and not r.get("failed"):
            cov[(r["label"], r["drive"], r["seed"])] = r["cov"]
    out = {}
    for lb in cells_needed:
        res = {}
        for T in (10, 30):
            by = defaultdict(list)
            for (l, d, s), cv in cov.items():
                if l == lb:
                    by[d].append(cv[str(T)] - cov[("base", d, s)][str(T)])
            res[T] = float(np.mean([np.mean(v) for v in by.values()]))        # mean of the drive means
        out[lb] = res
    return out


def unrounded_power(cells_needed):
    X, _ = DA.load(DET_OUT)
    thr = {w: DA.thresholds(X, w) for w in ("init", "bias")}
    dthr = {w: DA.donor_thresholds(X, w) for w in ("init", "bias")}
    out = {}
    for lb in cells_needed:
        w = DA.win_of(lb.split(":")[0]); dl = DA.deltas(X, lb, w)
        pooled, donor = defaultdict(list), defaultdict(list)
        for drv, m in dl.items():
            for s, (dd, don) in m.items():
                x = dd["nis_mean"]
                if not np.isfinite(x):
                    continue
                pooled[drv].append(float(S.rejects(x, thr[w]["nis_mean"], "two")))
                donor[drv].append(float(S.rejects(x, dthr[w]["nis_mean"][don], "two")))
        out[lb] = (float(np.mean([np.mean(v) for v in pooled.values()])), float(np.mean([np.mean(v) for v in donor.values()])))
    return out


def write(rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "grid_long.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "T", "delta", "power_pooled", "power_donor", "harm_cut", "vis_cut", "threshold", "quadrant"])
        for r in rows:
            for (h, v, th), q in r["asg"].items():
                w.writerow([r["cell"], r["T"], repr(r["delta"]), repr(r["power_pooled"]), repr(r["power_donor"]), h, v, th, q])
    with open(OUT / "stability.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "T", "delta", "power_pooled", "power_donor", "modal_quadrant", "n_same", "n_total", "status"])
        for r in rows:
            w.writerow([r["cell"], r["T"], repr(r["delta"]), repr(r["power_pooled"]), repr(r["power_donor"]), r["modal"], r["n_modal"], r["n_total"], r["status"]])
    lines = ["# Cut-off sensitivity of the Section 6 classification (post hoc), unrounded inputs", "",
             "Settings: harm cut-off in {-0.05, -0.10, -0.15} x visibility cut-off in {0.2, 0.4, 0.6} x threshold in {pooled, within-donor} = 18. "
             "'n same' = settings that give the modal quadrant; 'stable' = 18/18, else 'boundary'. Delta and power are not rounded before classification "
             "(the table prints 4 decimals; the CSV files keep full precision).", "",
             "| cell | T | delta | power pooled | power donor | modal quadrant | n same /18 | status |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['cell']} | {r['T']} | {r['delta']:+.4f} | {r['power_pooled']:.2f} | {r['power_donor']:.2f} | {r['modal']} | {r['n_modal']} | {r['status']} |")
    n = Counter((r["T"], r["status"]) for r in rows)
    lines += ["", f"Counts: T=10 stable {n[(10, 'stable')]}, boundary {n[(10, 'boundary')]}; T=30 stable {n[(30, 'stable')]}, boundary {n[(30, 'boundary')]}."]
    (OUT / "stability.md").write_text("\n".join(lines) + "\n")


def read_old():
    st = {}
    for r in csv.DictReader(open(OLD / "stability.csv")):
        st[(r["cell"], int(r["T"]))] = r
    gl = {}
    for r in csv.DictReader(open(OLD / "grid_long.csv")):
        gl[(r["cell"], int(r["T"]), float(r["harm_cut"]), float(r["vis_cut"]), r["threshold"])] = r["quadrant"]
    return st, gl


def main():
    c2_rounded = tt.parse_cal_table(tt.C2_REPORT.read_text())
    cells = list(c2_rounded)
    assert len(cells) == 38, len(cells)
    dl = unrounded_deltas(cells)
    pw = unrounded_power(cells)
    # --- checks of the reproduction of the rounded inputs
    bad_d = [(c, T, f"{dl[c][T]:+.3f}", c2_rounded[c][k]) for c in cells for T, k in ((10, "d10"), (30, "d30")) if abs(round(dl[c][T], 3) - c2_rounded[c][k]) > 1e-9]
    pw_old = {}
    for r in csv.DictReader(open(POWER_CSV)):
        if r["detector"] == "nis_mean":
            pw_old[r["cell"]] = (float(r["pooled_two"]), float(r["donor_two"]))
    bad_p = [(c, pw[c], pw_old[c]) for c in cells if abs(pw[c][0] - pw_old[c][0]) > 5.1e-5 or abs(pw[c][1] - pw_old[c][1]) > 5.1e-5]
    print("delta reproduces the printed 3-decimal values:", "all 76" if not bad_d else f"MISMATCH {bad_d}")
    print("power reproduces power_all.csv to 4 decimals:", "all 38 x 2" if not bad_p else f"MISMATCH {bad_p}")
    if bad_d or bad_p:
        sys.exit(1)
    c2 = {c: {"d10": dl[c][10], "d30": dl[c][30]} for c in cells}
    rows = ts.build(c2, pw)
    write(rows)

    # --- comparison with the 2026-10-31 outputs
    old_st, old_gl = read_old()
    new_st = {(r["cell"], r["T"]): r for r in rows}
    assert set(old_st) == set(new_st)
    changed_asg = []                                       # (cell, T, harm, vis, thr, old, new)
    for r in rows:
        for (h, v, th), q in r["asg"].items():
            o = old_gl[(r["cell"], r["T"], h, v, th)]
            if o != q:
                changed_asg.append((r["cell"], r["T"], h, v, th, o, q))
    main_changed, status_changed, n_changed, modal_changed = [], [], [], []
    for k, r in new_st.items():
        o = old_st[k]
        om, nm = o["modal_quadrant"], r["modal"]
        if int(o["n_same"]) != r["n_modal"]:
            n_changed.append((k, int(o["n_same"]), r["n_modal"]))
        if o["status"] != r["status"]:
            status_changed.append((k, o["status"], r["status"]))
        if om != nm:
            modal_changed.append((k, om, nm))
        if old_gl[(k[0], k[1], *MAIN[:2], MAIN[2])] != r["asg"][MAIN]:
            main_changed.append((k, old_gl[(k[0], k[1], *MAIN[:2], MAIN[2])], r["asg"][MAIN]))
    cnt = lambda st, s: sum(1 for x in st if x["status"] == s)
    old_stable, old_bound = cnt(old_st.values(), "stable"), cnt(old_st.values(), "boundary")
    new_stable, new_bound = cnt(new_st.values(), "stable"), cnt(new_st.values(), "boundary")
    # rounding effect on delta (all cells whose unrounded value is within 0.0006 of any of the three harm cuts)
    near = [(c, T, dl[c][T]) for c in cells for T in (10, 30) for h in ts.HARM_CUTS if abs(dl[c][T] - h) < 6e-4]
    # power on a boundary?
    allp = [(c, k, pw[c][j]) for c in cells for j, k in enumerate(("pooled", "donor"))]
    on_bound = [(c, k, p, v) for c, k, p in allp for v in ts.VIS_CUTS if abs(p - v) < 1e-9]
    nearest = sorted(((abs(p - v), c, k, p, v) for c, k, p in allp for v in ts.VIS_CUTS))[:4]
    # which of the 76 assignments of the rounded run sat exactly on a harm cut after rounding
    tie_old = [(c, T, f"{c2_rounded[c]['d%d' % T]:+.3f}") for c in cells for T in (10, 30) for h in ts.HARM_CUTS
               if abs(c2_rounded[c]["d%d" % T] - h) < 1e-9]

    old_main = {k: old_gl[(k[0], k[1], MAIN[0], MAIN[1], MAIN[2])] for k in new_st}
    write_diff(old_main, rows, old_st, new_st, dl, c2_rounded, changed_asg, main_changed, status_changed, n_changed, modal_changed,
               (old_stable, old_bound, new_stable, new_bound), near, on_bound, nearest, tie_old)
    print(f"stable/boundary old {old_stable}/{old_bound}  new {new_stable}/{new_bound}")
    print("assignments changed (cell,T,setting):", len(changed_asg), "| (cell,T) with a changed main-setting class:", len(main_changed),
          "| status changed:", len(status_changed), "| n_same changed:", len(n_changed), "| modal changed:", len(modal_changed))
    for x in changed_asg:
        print("  ", x)
    print("power on a boundary:", on_bound, "nearest:", [(round(d, 4), c, k, round(p, 4), v) for d, c, k, p, v in nearest])


def write_diff(old_main, rows, old_st, new_st, dl, c2r, changed_asg, main_changed, status_changed, n_changed, modal_changed, counts, near, on_bound, nearest, tie_old):
    old_stable, old_bound, new_stable, new_bound = counts
    L = ["# 用未捨入的值重做分類：新舊比較（2026-11-18）", "",
         "新輸出：`runs/taxonomy_sens_20261118/{grid_long.csv, stability.csv, stability.md}`；舊輸出：`runs/taxonomy_sens_20261031/`（未更動）。"
         "產生腳本：`scripts/taxonomy_sens_unrounded.py`（舊腳本為 `scripts/taxonomy_sensitivity.py`，分類函式沿用、未修改）。", "",
         "## 1. 舊輸出怎麼來的", "",
         "`scripts/taxonomy_sensitivity.py` 讀兩個輸入：(i) `runs/c2_formal_20261025/report_auto.md` §3 印出的 Δ10、Δ30（小數三位，經 `scripts/taxonomy_table.parse_cal_table`）；"
         "(ii) `runs/c2_detectors_20261031/tables/power_all.csv` 的 `nis_mean` 偵測力（`pooled_two`、`donor_two`，小數四位）。"
         "然後對 38 個水準 × T∈{10, 30} = 76 個指派，在 3 個傷害界線 {−0.05, −0.10, −0.15} × 3 個可見界線 {0.2, 0.4, 0.6} × 2 個門檻 {pooled, donor} = 18 組設定下分類"
         "（harmful ⇔ Δ ≤ 界線 + 1e-9；visible ⇔ 偵測力 ≥ 界線 − 1e-9）。", "",
         "## 2. 新做法", "",
         "- Δ：從 `runs/c2_formal_20261025/merged/results_formal.jsonl`（setting == \"cal\"、gate == True）重算，每個 drive 先對 6 個種子取配對差平均，再對 17 個 drive 取平均；"
         "估計量與原報告相同。",
         "- 偵測力：用 `scripts/c2_detectors_analyze.py` 的函式從 `runs/c2_detectors_20261031/out/results.jsonl` 重算（pooled 與 within-donor 兩種門檻），不做 bootstrap 區間。",
         "- 分類：沿用 `taxonomy_sensitivity.classify／stability／build`，一行未改。delta、power 欄在新 CSV 中保留完整精度。",
         "- 驗證：新算 Δ 四捨五入到三位後與舊輸入 76 個值全部一致；新算偵測力四捨五入到四位後與 `power_all.csv` 的 38 × 2 個值全部一致。", "",
         "## 3. 結果", "",
         f"- **stable／boundary 個數：舊 {old_stable}／{old_bound}，新 {new_stable}／{new_bound}。**"
         + ("（與論文的 48／28 相同）" if (new_stable, new_bound) == (48, 28) else "（與論文的 48／28 不同）"),
         f"- 18 組設定逐列比較，分類改變的指派（水準, T, 設定）共 **{len(changed_asg)}** 個。",
         f"- 主設定（傷害 −0.10、可見 0.4、pooled）分類改變的（水準, T）：{len(main_changed)} 個。",
         f"- n_same 改變的（水準, T）：{len(n_changed)} 個；stable／boundary 判定改變的：{len(status_changed)} 個；modal 象限改變的：{len(modal_changed)} 個。", ""]
    if changed_asg:
        L += ["### 3.1 分類改變的指派", "", "| 水準 | T | 傷害界線 | 可見界線 | 門檻 | 舊 | 新 |", "|---|---|---|---|---|---|---|"]
        for c, T, h, v, th, o, n in changed_asg:
            L.append(f"| {c} | {T} | {h} | {v} | {th} | {o} | {n} |")
        L.append("")
        L += ["### 3.2 這些（水準, T）的整體變化", "", "| 水準 | T | 未捨入 Δ | 舊 Δ（捨入） | 主設定舊 → 新 | n_same 舊 → 新 | 狀態舊 → 新 | modal 舊 → 新 |", "|---|---|---|---|---|---|---|---|"]
        keys = sorted({(c, T) for c, T, *_ in changed_asg}, key=lambda k: list(new_st).index(k))
        for k in keys:
            o, n = old_st[k], new_st[k]
            L.append(f"| {k[0]} | {k[1]} | {dl[k[0]][k[1]]:.5f} | {c2r[k[0]]['d%d' % k[1]]:+.3f} | {old_main[k]} → {n['asg'][MAIN]} | {o['n_same']} → {n['n_modal']} | {o['status']} → {n['status']} | "
                     f"{o['modal_quadrant']} → {n['modal']} |")
        L.append("")
    L += ["## 4. 其他檢查", "",
          f"- 捨入後剛好落在傷害界線上的舊 Δ（≤ 界線 + 1e-9 會判 harmful）：{', '.join(f'{c} T={T} ({v})' for c, T, v in tie_old) if tie_old else '無'}。",
          f"- 未捨入 Δ 與任一傷害界線的距離小於 0.0006 的指派：{', '.join(f'{c} T={T} ({v:.5f})' for c, T, v in near) if near else '無'}。",
          f"- 偵測力（未捨入，pooled 與 donor 共 76 個值）剛好等於 0.2／0.4／0.6 的個數：{len(on_bound)}。距離界線最近的 4 個值："
          + "；".join(f"{c} {k} = {p:.4f}（距 {v} 為 {d:.4f}）" for d, c, k, p, v in nearest) + "。", ""]
    L += ["## 5. 對論文與 Fig. 4 的影響", "",
          "- 唯一改變的是 **bias drift k = 3、T = 10 s**：未捨入 Δ = −0.09992，不滿足 Δ ≤ −0.10，所以在傷害界線 −0.10 的 6 組設定下由 harmful 變 not harmful；"
          "傷害界線 −0.05 的 6 組仍是 harmful、−0.15 的 6 組仍是 not harmful，故 n_same 仍是 12/18、仍是 boundary，stable／boundary 個數不變（48／28）。",
          "- 主設定下該格由「harmful & invisible」變「not harmful & invisible」。T = 10 s 的主設定象限計數：harmful & invisible 由 13 變 12，not harmful & invisible 由 19 變 20"
          "（新圖與新 CSV 的計數一致：T=10 為 12／5／20／1，T=30 為 10／2／22／4；順序為 harmful&invisible／harmful&visible／not harmful&invisible／not harmful&visible）。",
          "- 該格的 modal 象限也由 harmful & invisible 變 not harmful & invisible（12 組對 6 組）。論文若寫「k = 3 在 T = 10 s 為 harmful」或 Table 2 的 Δ10 = −0.100 被當作達到傷害界線，需要改寫；"
          "Table 2 的 −0.100 是四捨五入的顯示值，未捨入值為 −0.09992。",
          "- 新圖 `paper_A/fig/fig3_taxonomy_heatmap_v9.{png,pdf}`（由 `paper_A/make_fig4_v9.py` 產生，沿用 `make_figs_A_extra.fig3_heatmap()`）。"
          "與現行 `fig3_taxonomy_heatmap.png` 逐像素比較（300 dpi、2106×2022）：差異像素全部落在 T = 10 s 面板、bias drift 列、k = 3 那一格（x 1.67–2.10 in、y 0.90–1.30 in 對應該格），"
          "其餘格子完全相同。該格由橘色（harmful & invisible，較淡，12/18）變灰色（not harmful & invisible，較淡，12/18）。以 Read 工具目視新圖確認。",
          "- 既有的 `fig3_taxonomy_heatmap.{png,pdf}` 與 `runs/taxonomy_sens_20261031/` 皆未更動。", ""]
    (OUT / "diff_vs_20261031.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
