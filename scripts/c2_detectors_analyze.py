#!/usr/bin/env python
"""POST HOC -- not part of C2 §12 preregistration.  Analysis of the full-scale 'other detectors' run -> runs/c2_detectors_20261031/detectors.md (+ tables/*.csv).
Paired detection power with §12.4 seed-pair thresholds (5 % FA, two-sided primary), drive-cluster bootstrap CIs, within-donor thresholds as sensitivity,
and the reproduction check of detector (a) against runs/c2_formal_20261025."""
import argparse, csv, json, re, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts")); sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import c2_detectors_lib as D
import c2_supp_lib as S
from coast import c2, c2_analysis as A

FAULT_SEEDS = (1000, 1001, 1002, 1003, 1004, 1005)
BASE_ALL = tuple(range(1000, 1012))
DROP = -0.10


def win_of(cls):
    return "bias" if cls == "biasdrift" else "init"


def load(out):
    cells = [json.loads(l) for l in open(Path(out) / "results.jsonl") if l.strip()]
    X = defaultdict(lambda: defaultdict(dict))     # label -> drive -> seed -> cell
    for c in cells:
        if not c.get("failed"):
            X[c["label"]][c["drive"]][c["seed"]] = c
    return X, cells


def thresholds(X, win, alpha=0.05, seeds=None):
    """pooled seed-pair thresholds per detector from baseline seeds 1000-1011."""
    thr = {}
    for d in D.DETS:
        by = {drv: {s: c["det"][win][d] for s, c in m.items() if seeds is None or s in seeds} for drv, m in X["base"].items()}
        thr[d] = S.pair_thr(D.pooled_pair_diffs(by), alpha)
    return thr


def donor_thresholds(X, win):
    """within-donor thresholds (c2_supp item 3 definition): centre each baseline run on its drive mean, all ordered pairs of different runs sharing a donor."""
    out = {}
    for d in D.DETS:
        runs = [(drv, c["donor"], c["det"][win][d]) for drv, m in X["base"].items() for c in m.values()]
        out[d] = {don: S.pair_thr(v) for don, v in S.within_donor_pair_diffs(runs).items()}
    return out


def deltas(X, label, win):
    """drive -> seed -> {det: x_fault - x_base} (finite only), plus donor."""
    out = defaultdict(dict)
    for drv, m in X[label].items():
        for s, c in m.items():
            b = X["base"].get(drv, {}).get(s)
            if b is None:
                continue
            out[drv][s] = ({d: c["det"][win][d] - b["det"][win][d] for d in D.DETS}, c["donor"])
    return out


def power_cell(dl, thr, mode, dthr=None, thrB=None):
    """dict det (+'any5' union of the 5 non-NIS, 'any6') -> (power, lo, hi) as drive-cluster mean/CI.  dthr: use within-donor thresholds."""
    per = {k: defaultdict(list) for k in D.DETS + ("any5", "any6", "any5B")}
    for drv, m in dl.items():
        for s, (dd, don) in m.items():
            rj = {}
            for d in D.DETS:
                x = dd[d]
                if not np.isfinite(x):
                    continue
                t = dthr[d][don] if dthr is not None else thr[d]
                rj[d] = bool(S.rejects(x, t, mode)); per[d][drv].append(float(rj[d]))
            if thrB is not None and all(np.isfinite(dd[d]) for d in D.DETS):
                per["any5B"][drv].append(float(any(S.rejects(dd[d], thrB[d], mode) for d in D.DETS if d != "nis_mean")))
            if len(rj) == len(D.DETS):
                per["any5"][drv].append(float(any(rj[d] for d in D.DETS if d != "nis_mean"))); per["any6"][drv].append(float(any(rj.values())))
    res = {}
    for k, by in per.items():
        dm = np.array([np.mean(v) for v in by.values() if len(v)])
        res[k] = (float(dm.mean()), *D.boot_ci(dm)) if len(dm) else (float("nan"),) * 3
    return res


def union_fa(X, thr, win, mode="two"):
    """false-alarm rate of the union of detectors on fault-free seed pairs (in-sample thresholds; pairs are strongly dependent)."""
    n = 0; r5 = 0; r6 = 0; ind = defaultdict(int)
    for drv, m in X["base"].items():
        ks = sorted(m)
        for a in ks:
            for b in ks:
                if a == b:
                    continue
                rj = {d: bool(S.rejects(m[a]["det"][win][d] - m[b]["det"][win][d], thr[d], mode)) for d in D.DETS}
                n += 1; r5 += any(v for d, v in rj.items() if d != "nis_mean"); r6 += any(rj.values())
                for d, v in rj.items():
                    ind[d] += v
    return dict(n=n, any5=r5 / n, any6=r6 / n, **{d: ind[d] / n for d in D.DETS})


def fmt(p, lo=None, hi=None):
    if not np.isfinite(p):
        return "n/a"
    s = "0" if p == 0 else f"{p:.2f}"
    return s if lo is None else f"{s} [{lo:.2f},{hi:.2f}]"


def formal_reference(formal_dir):
    """formal cells (cal), formal paired NIS power by label from c2_analysis, formal d10/d30 drive means, and the parsed report_auto section-3 PAIRED NIS two column."""
    fd = Path(formal_dir)
    cells = A.read_jsonl([fd / "merged/results_formal.jsonl", fd / "merged/results_base.jsonl"])
    cal = [c for c in cells if c["setting"] == "cal" and not c.get("failed")]
    thr = {w: A.calibrate_pairs(cal, "cal", win=w) for w in ("init", "bias")}
    labels = sorted({c["label"] for c in cal if c["label"] != "base"})
    ref = {}
    for lb in labels:
        cls = lb.split(":")[0]; w = win_of(cls)
        p, lo, hi, n = A.paired_power(cal, thr[w], lb, "cal", "nis", "two")
        dm = {T: np.mean([np.mean(v) for v in A.paired_delta(cal, lb, "cal", T).values()]) for T in (10, 30)}
        ref[lb] = dict(p=p, d10=float(dm[10]), d30=float(dm[30]))
    md = (fd / "report_auto.md").read_text().split("## 3. R = calibrated")[1].split("## 4. R conservative")[0]
    parsed = {}
    for l in md.splitlines():
        if l.startswith("| ") and ":" in l.split("|")[1]:
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            v = c[7]
            parsed[c[0]] = 0.0 if v.startswith("0 ") else float(v)
    return cal, ref, parsed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "runs/c2_detectors_20261031/out")); ap.add_argument("--dest", default=str(ROOT / "runs/c2_detectors_20261031"))
    ap.add_argument("--formal", default=str(ROOT / "runs/c2_formal_20261025")); ap.add_argument("--compute-note", default="")
    a = ap.parse_args()
    X, cells = load(a.out); dest = Path(a.dest); (dest / "tables").mkdir(exist_ok=True)
    labels = [c2.fault(cls, v)["label"] for cls, (_, vals) in c2.FAULT_GRID.items() for v in vals]
    nfail = sum(1 for c in cells if c.get("failed"))
    thr = {w: thresholds(X, w) for w in ("init", "bias")}; thrB = {w: thresholds(X, w, 0.01) for w in ("init", "bias")}; dthr = {w: donor_thresholds(X, w) for w in ("init", "bias")}
    fcal, ref, parsed = formal_reference(a.formal)
    P = {}; PU = {}; PD = {}
    for lb in labels:
        w = win_of(lb.split(":")[0]); dl = deltas(X, lb, w)
        P[lb] = power_cell(dl, thr[w], "two", thrB=thrB[w]); PU[lb] = power_cell(dl, thr[w], "up"); PD[lb] = power_cell(dl, thr[w], "two", dthr[w])
    # csv
    with open(dest / "tables/power_all.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["cell", "detector", "pooled_two", "lo", "hi", "pooled_up", "up_lo", "up_hi", "donor_two", "donor_lo", "donor_hi"])
        for lb in labels:
            for k in D.DETS + ("any5", "any6", "any5B"):
                wr.writerow([lb, k, *[f"{v:.4f}" for v in P[lb][k]], *[f"{v:.4f}" for v in PU[lb][k]], *[f"{v:.4f}" for v in PD[lb][k]]])
    # check (a)
    chk = []
    for lb in labels:
        chk.append((lb, P[lb]["nis_mean"][0], ref[lb]["p"], parsed.get(lb, float("nan"))))
    bad = [(lb, m, r, p) for lb, m, r, p in chk if abs(m - r) > 0.02 or (np.isfinite(p) and abs(m - p) > 0.02)]
    # cell-level NIS reproduction (new run vs formal results stat)
    fnis = {(c["label"], c["drive"], c["seed"]): A.stat(c, "nis") for c in fcal}
    dmax = 0.0; nmatch = 0; miss = 0
    for lb in ["base"] + labels:
        for drv, m in X[lb].items():
            for s, c in m.items():
                k = (lb, drv, s); w = win_of(c["cls"]) if lb != "base" else "init"
                if k in fnis:
                    dmax = max(dmax, abs(c["det"][w]["nis_mean"] - fnis[k])); nmatch += 1
                else:
                    miss += 1
    # F1-drop cells
    drop = [lb for lb in labels if ref[lb]["d10"] <= DROP or ref[lb]["d30"] <= DROP]
    fa = {w: union_fa(X, thr[w], w) for w in ("init", "bias")}
    L = []; W = L.append
    W("POST HOC — not part of C2 §12 preregistration\n")
    W("# C2 other-detector analysis at full scale (2026-10-31)\n")
    W("Seen-after-the-fact analysis, answering the reviewer line 'checking only mean NIS is a straw man'. No p-values; no change to F1/F2. Inferences are marked 【推論】. "
      "Scripts: scripts/c2_detectors.py, c2_detectors_lib.py, c2_detectors_analyze.py; raw output runs/c2_detectors_20261031/out/results.jsonl (not for git).\n")
    W("## Design\n")
    W(f"- Worlds: 17 drives x fault seeds 1000-1005 (the C2 formal seeds), R = cal, gate on, binned resampler, regular synthetic IMU; ALL {len(labels)} grid levels + same-world baseline (no cell subset). Baseline-only seeds 1006-1011 for thresholds. Failed-init cells: {nfail}.")
    W("- Detectors (per run, over accepted post-burn-in updates; window 'init' = after init+120 s, 'bias' = after the bias ramp, used for biasdrift as in §12.1): "
      "(a) mean NIS; (b) maximum over 30-s trailing windows of the mean NIS; (c) lag-1 autocorrelation of the standardised position innovation (E,N averaged); "
      f"(d) Ljung-Box Q at fixed lag h = {D.LB_LAG} (E,N averaged; Q = n(n+2) sum r_k^2/(n-k), over consecutive accepted updates); "
      "(e) bias-estimate 60-s change, mean of squared change in units of the filter's own random-walk sigma q*sqrt(60) (6 components); (f) mean b'P_b^-1 b of the accel+gyro bias estimates.")
    W("- Threshold: §12.4 convention. For each detector, pooled seed-pair differences x_a - x_b of fault-free runs of the same drive (12 seeds -> 132 ordered pairs x 17 drives = 2244), 2.5 % per tail (two-sided, primary) or 5 % (one-sided up). "
      "Paired power = share of (fault - same-world baseline) differences beyond the threshold; drive mean over 6 seeds; 95 % drive-cluster bootstrap CI (2000 resamples). Exactly 0 = undetectable at this threshold, not 'no effect'.")
    W("- Sensitivity: within-donor thresholds (c2_supp item 3 definition: baseline runs centred on their drive mean, all ordered pairs sharing a donor; a fault cell is judged against its own donor's threshold). "
      "'any of (b)-(f), Bonferroni' = union of the five non-NIS detectors each at alpha/5 (0.5 % per tail), so its family-wise false alarm stays near 5 %; the uncorrected union ('any5' in tables/power_all.csv) inflates false alarms (see below) and is not used in the text.\n")
    W("## Thresholds (two-sided half-width, paired units)\n")
    W("| window | " + " | ".join(D.DETS) + " |"); W("|---|" + "---|" * len(D.DETS))
    for w in ("init", "bias"):
        W(f"| {w} | " + " | ".join(f"{thr[w][d]['hi']:.3g}" for d in D.DETS) + " |")
    W("\nFalse-alarm rate on the fault-free seed pairs themselves (in-sample, two-sided; pairs are dependent so this is a consistency check only): "
      + "; ".join(f"{w}: " + ", ".join(f"{k} {fa[w][k]:.3f}" for k in D.DETS + ("any5", "any6")) for w in ("init", "bias")) + "\n")
    W(f"## 1. Main table: faults whose coverage drop is >= 0.10 (mean d10 or d30 <= -0.10, R=cal, from the formal run), paired two-sided power [95% CI]\n")
    W("| cell | d10 | d30 | " + " | ".join(D.DET_NAMES[d] for d in D.DETS) + " | any of (b)-(f), Bonferroni |"); W("|---|---|---|" + "---|" * (len(D.DETS) + 1))
    for lb in drop:
        W(f"| {lb} | {ref[lb]['d10']:+.2f} | {ref[lb]['d30']:+.2f} | " + " | ".join(fmt(*P[lb][d]) for d in D.DETS) + f" | {fmt(*P[lb]['any5B'])} |")
    W("\n## 2. The cells the reviewer question is about\n")
    W("Best single detector, two-sided pooled threshold / within-donor threshold / one-sided up (pooled).\n")
    W("| cell | d10 | d30 | best detector (pooled two-sided) | power [CI] | best within-donor | max over detectors, one-sided up | any of (b)-(f), Bonferroni |"); W("|---|---|---|---|---|---|---|---|")
    focus = [lb for lb in labels if lb.split(":")[0] in ("delay", "gap", "offset", "transpose", "yaw90") or lb in ("qscale:0.3", "qscale:0.1", "biasdrift:3", "biasdrift:6", "biasdrift:16", "biasdrift:1")]
    for lb in focus:
        bd = max(D.DETS, key=lambda d: P[lb][d][0] if np.isfinite(P[lb][d][0]) else -1); bdd = max(D.DETS, key=lambda d: PD[lb][d][0] if np.isfinite(PD[lb][d][0]) else -1)
        bu = max(D.DETS, key=lambda d: PU[lb][d][0] if np.isfinite(PU[lb][d][0]) else -1)
        W(f"| {lb} | {ref[lb]['d10']:+.2f} | {ref[lb]['d30']:+.2f} | {bd} | {fmt(*P[lb][bd])} | {bdd} {fmt(PD[lb][bdd][0])} | {bu} {fmt(PU[lb][bu][0])} | {fmt(P[lb]['any5B'][0])} |")
    W("\n## 3. All cells: paired two-sided power, pooled threshold (CI in tables/power_all.csv)\n")
    W("| cell | d10 | d30 | " + " | ".join(D.DETS) + " | any5 (Bonf.) |"); W("|---|---|---|" + "---|" * (len(D.DETS) + 1))
    for lb in labels:
        W(f"| {lb} | {ref[lb]['d10']:+.2f} | {ref[lb]['d30']:+.2f} | " + " | ".join(fmt(P[lb][d][0]) for d in D.DETS) + f" | {fmt(P[lb]['any5B'][0])} |")
    W("\n## 4. Sensitivity: within-donor thresholds, paired two-sided power\n")
    W("| cell | " + " | ".join(D.DETS) + " | any5 (uncorrected) |"); W("|---|" + "---|" * (len(D.DETS) + 1))
    for lb in labels:
        W(f"| {lb} | " + " | ".join(fmt(PD[lb][d][0]) for d in D.DETS) + f" | {fmt(PD[lb]['any5'][0])} |")
    S9 = (1000, 1001, 1002, 1006, 1007, 1008, 1009, 1010, 1011)
    W("\n## 4b. Threshold stability: the 9-baseline-seed set of the reduced c2_supp item 2 vs the 12 seeds used here (pooled, two-sided)\n")
    W("Two-sided half-width, window init / bias: " + "; ".join(f"{d}: " + " / ".join(f"{thresholds(X, w, seeds=S9)[d]['hi']:.3g} vs {thr[w][d]['hi']:.3g}" for w in ('init', 'bias')) for d in D.DETS) + "\n")
    W("| cell | detector | power with 12-seed threshold | power with 9-seed threshold |"); W("|---|---|---|---|")
    t9 = {w: thresholds(X, w, seeds=S9) for w in ("init", "bias")}
    for lb in ("qscale:0.3", "qscale:0.1", "biasdrift:6", "biasdrift:16", "gap:4", "lever:16", "rscale:4"):
        w = win_of(lb.split(":")[0]); p9 = power_cell(deltas(X, lb, w), t9[w], "two")
        for d in D.DETS:
            if abs(p9[d][0] - P[lb][d][0]) >= 0.05:
                W(f"| {lb} | {d} | {P[lb][d][0]:.2f} | {p9[d][0]:.2f} |")
    W("\n【推論】 bias_chi2 and bias_drift are heavy-tailed across runs (a few drives/seeds give chi2 in the thousands), so their pooled 97.5 % quantile moves a lot with the seed set; the shift caused by qscale:0.3 is a steady 7-8x baseline on 15 of 17 drives. The qscale:0.3 'detection' by bias_chi2 is therefore threshold-fragile and should be quoted together with the 9-seed result and the within-donor value.\n")
    W("\n## 5. Check: detector (a) vs C2 formal report_auto §3 (paired NIS two-sided power)\n")
    W(f"Cell-level: {nmatch} cells compared (new run vs stored formal stats), max |NIS-mean difference| = {dmax:.3g}; cells without a formal counterpart: {miss}.")
    W(f"Power-level: {len(chk)} cells; power from this run vs power recomputed from the formal jsonl (c2_analysis) vs the number printed in report_auto §3 (2 decimals). Differences > 0.02: {len(bad)}.\n")
    if bad:
        W("| cell | this run | formal recomputed | report_auto |"); W("|---|---|---|---|")
        for lb, m, r, p in bad:
            W(f"| {lb} | {m:.3f} | {r:.3f} | {p:.2f} |")
    W(f"\nmax |this run - formal recomputed| over cells = {max(abs(m - r) for _, m, r, _ in chk):.4f}; max |this run - printed| = {max(abs(m - p) for _, m, _, p in chk if np.isfinite(p)):.4f}.\n")
    if a.compute_note:
        W("## Compute\n"); W(a.compute_note + "\n")
    g = lambda lb, d: P[lb][d][0]
    W("## Reading\n")
    W("Question: does any detector see delay, gap, qscale:0.3 or biasdrift k=3/6?\n")
    W(f"- delay (all levels), gap (all levels), offset (all levels): no. Best single detector over all six reaches {max(max(P[lb][d][0] for d in D.DETS) for lb in labels if lb.startswith(('delay','gap')) ):.2f} (delay/gap, any level), offset exactly 0; within-donor thresholds do not raise it; the best one-sided-up value is {max(PU[lb][d][0] for lb in labels if lb.startswith(('delay','gap','offset')) for d in D.DETS):.2f} (section 2). The Bonferroni union is {max(P[lb]['any5B'][0] for lb in labels if lb.startswith(('delay','gap'))):.2f} at most.")
    W(f"- biasdrift k=3 / k=6: no (best detector {max(g('biasdrift:3', d) for d in D.DETS):.2f} / {max(g('biasdrift:6', d) for d in D.DETS):.2f}); only k=16 is visible, to the bias-estimate change (e) {g('biasdrift:16','bias_drift'):.2f} and to bias+P chi2 (f) {g('biasdrift:16','bias_chi2'):.2f} (the latter drops to 0.54 with the 9-seed threshold; (e) is stable). Mean NIS, window max, autocorrelation and Ljung-Box are 0 for every biasdrift level.")
    W(f"- qscale:0.3: NO for the innovation-based detectors (a)-(e) (<= {max(g('qscale:0.3', d) for d in D.DETS if d != 'bias_chi2'):.2f}); the bias+P chi2 (f) reaches {g('qscale:0.3','bias_chi2'):.2f} at the 12-seed pooled threshold (within-donor {PD['qscale:0.3']['bias_chi2'][0]:.2f}, 9-seed threshold 0.05, section 4b), i.e. the one case where a non-NIS detector sees a Q-scale error, and fragile. qscale:0.1 is seen by (f) at {g('qscale:0.1','bias_chi2'):.2f}.")
    W(f"- Where non-NIS detectors do add: lever (window max (b) {g('lever:16','w30max'):.2f} vs NIS {g('lever:16','nis_mean'):.2f} at 16 m; Ljung-Box (d) {g('lever:4','lb10'):.2f} at 4 m where NIS is {g('lever:4','nis_mean'):.2f}), and rscale (NIS is already ~1). transpose / yaw90: at most {max(g('transpose:1', d) for d in D.DETS):.2f} / {max(g('yaw90:1', d) for d in D.DETS):.2f}.")
    W("- offset and lever <= 2 m, delay, gap: undetectable by every detector tried; these remain 'absorbed' errors in the sense of the paper. The 'straw man' objection is therefore answered for these classes: five further statistics, a within-donor threshold and one-sided variants do not recover them. 【推論】 The reason is structural, not a power problem: these faults leave the innovation sequence statistically unchanged (delay, gap, offset) or move the bias estimate within what Q allows (biasdrift k<=6).\n")
    W("Caveats: post hoc; thresholds are seed-pair (conservative, power is a lower bound); detectors (b)-(f) and the Ljung-Box lag are my choices made after seeing C2; the bias+P chi2 and bias-change statistics use the filter's internal bias states, which a deployed monitor may not export; 6 fault seeds per drive, drive-cluster CIs over 17 drives.\n")
    (dest / "detectors.md").write_text("\n".join(L))
    print("wrote", dest / "detectors.md", "bad", len(bad), "dmax", dmax)


if __name__ == "__main__":
    main()
