#!/usr/bin/env python
"""Tables of the article and of Online Resource 1 that are built from the result files, as Markdown.

    python -I scripts/make_tables.py [--results-dir results/exp2] [--out-dir results/recomputed/tables]

Reads results/exp2/result_r2.json (frozen analysis), results/exp2/posthoc_20261128/{excess_flags,bank_flags}.json and results/exp2/posthoc_20261130/posthoc_v14.json,
and writes one .md file per table.  Point --results-dir at the output of the recomputation (results/recomputed, see README) to rebuild the tables from the per-run summaries.
Tables: Table 4 of the article (table4.md); Tables S4, S5, S9, S9b, S10b, S12 of Online Resource 1 (s4.md, s5.md, s9.md, s9b.md, s10b.md, s12.md).  The table of worlds and flagged worlds
by noise day (s9c.md; not part of Online Resource 1) needs numbers that are split by noise day; they are not in the released files (they identify the recording dates of the noise pool), so s9c.md is written only when
--v14 points at a file that has them (author side, r2_posthoc_v14.py --keep-noise-day-detail).
Rounding is done once, from the unrounded value, to the number of decimals shown."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RRATIO = {"4": "R ratio 1/16", "2.5": "R ratio 1/6.25", "1.5": "R ratio 1/2.25", "0.5": "R ratio 4"}
T4 = ["delay:0.3", "delay:0.5", "biasdrift:3", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.3", "qscale:0.1", "offset:16", "lever:16", "rscale:1.5", "rscale:4"]
S10B = ["delay:0.5", "biasdrift:16", "gap:4", "qscale:0.3", "qscale:0.1", "lever:16", "rscale:4"]
S12 = ["biasdrift:3", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "delay:0.3", "delay:0.5", "qscale:0.3", "qscale:0.1", "rscale:4", "lever:16", "offset:16"]
MINUS = "−"


def lab(level, cap=False):
    fam, val = level.split(":")
    s = {"delay": lambda: "delay 1 ms (perturbation)" if val == "0.001" else f"delay {val} s", "lever": lambda: f"lever arm {val} m", "offset": lambda: f"offset {val} m",
         "colorR": lambda: f"colored R {val} s", "qscale": lambda: f"Q ratio {val}", "rscale": lambda: RRATIO[val], "biasdrift": lambda: f"bias drift k = {val}",
         "biasdrift_late": lambda: f"late bias drift k = {val}", "gap": lambda: f"IMU gap {val} s", "transpose": lambda: "transposed alignment", "yaw90": lambda: "heading 90°"}[fam]()
    return s[0].upper() + s[1:] if cap else s


def sg(x, n=3, uni=False):
    if x is None:
        return "n/a"
    s = f"{x:+.{n}f}"
    return s.replace("-", MINUS) if uni else s


def ex(x, n=3):
    """Excess flagged share, with a Unicode minus; a value that rounds to zero is shown as +0.000."""
    return sg(0.0 if round(x, n) == 0 else x, n, True)


def ci(lo, hi, n=3, uni=False):
    return f"[{sg(lo, n, uni)}, {sg(hi, n, uni)}]"


def exci(lo, hi, n=3):
    return f"[{ex(lo, n)}, {ex(hi, n)}]"


def md(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def table4(R, X):
    rows = []
    for lb in T4:
        c = R["dcov"]["cal"][lb]; d = R["d"]["cal"][lb]; a = X["detectors"]["a"]["rows"][lb]; u = X["detectors"]["du"]["rows"][lb]
        rows.append([lab(lb, True), sg(c["10"]["mean"], 3, True), sg(c["30"]["mean"], 3, True), f"{sg(d['d_D1'], 3, True)} {ci(*d['ci_D1'], 3, True)}",
                     f"{ex(a['diff'])} {exci(*a['diff_ci'])}", f"{ex(u['diff'])} {exci(*u['diff_ci'])}"])
    return md(["Level", "Δ<sub>10</sub>", "Δ<sub>30</sub>", "d [95% interval]", "Position excess flagged share [95% interval]", "Velocity excess flagged share [95% interval]"], rows)


def s4(R):
    rows = []
    for lb in list(R["d"]["cal"])[:38]:                 # the 38 levels of the grid (three further levels are in Fig. S1 only)
        c = R["dcov"]["cal"][lb]
        rows.append([lab(lb), f"{sg(c['10']['mean'])} {ci(*c['10']['ci'], 2)}", f"{sg(c['30']['mean'])} {ci(*c['30']['ci'], 2)}", sg(c["60"]["mean"])])
    return md(["Level", "Δ10 [95% interval]", "Δ30 [95% interval]", "Δ60"], rows)


def s5(R):
    rows = []
    for lb in list(R["d"]["cal"])[:38]:
        x = R["d"]["cal"][lb]
        rows.append([lab(lb), x["window"], sg(x["N"]), f"{sg(x['d_D1'])} {ci(*x['ci_D1'])}", f"{sg(x['d_D2'])} {ci(*x['ci_D2'])}", f"{x['D3']['p_same']:.2f}", sg(x["D3"]["dz"], 2)])
    return md(["Level", "Window", "ΔNIS", "d (D1) [95% interval]", "d (D2) [95% interval]", "D3 same-sign share", "D3 dz"], rows)


def s9(R, X):
    keys = (("a", "Position run mean"), ("c1", "Position CUSUM"), ("c3_60", "Position window maximum"), ("du", "Velocity run mean"))
    rows = []
    for lb in X["levels"][:38]:
        row = [lab(lb)]
        for k, _ in keys:
            r = X["detectors"][k]["rows"][lb]
            row.append(f"{r['flag']:.3f}/{r['twin']:.3f} {ex(r['diff'])} {exci(*r['diff_ci'])}")
        rows.append(row)
    return md(["Level"] + [n for _, n in keys], rows)


def s9b(P):
    rows = []
    for lb in P["table4_levels"]:
        if lb not in P["C"]:
            continue
        r = P["C"][lb]
        rows.append([lab(lb), r["window"], f"{r['flag']:.3f} / {r['twin']:.3f}", f"{ex(r['diff'])} {exci(*r['diff_ci'])}"])
    return md(["Level", "Window", "Flagged share, fault worlds / twins", "Excess [95% interval]"], rows)


def s9c(P):
    A = P["A"]["by_window"]; rows = []
    if "n" not in A["init"]["table"]["twin"]:
        return None
    for k in range(8):
        rows.append([k + 1, A["init"]["table"]["twin"]["n"][k], A["init"]["table"]["val"]["n"][k], A["init"]["table"]["twin"]["flagged"][k], A["init"]["table"]["val"]["flagged"][k],
                     A["bias"]["table"]["twin"]["flagged"][k], A["bias"]["table"]["val"]["flagged"][k]])
    t, v, b = A["init"]["table"], A["init"]["table"], A["bias"]["table"]
    rows.append(["all", t["twin"]["n_all"], v["val"]["n_all"], f"{t['twin']['flagged_all']} ({t['twin']['rate_all']:.3f})", f"{v['val']['flagged_all']} ({v['val']['rate_all']:.3f})",
                 f"{b['twin']['flagged_all']} ({b['twin']['rate_all']:.3f})", f"{b['val']['flagged_all']} ({b['val']['rate_all']:.3f})"])
    return md(["Noise day", "Twins, worlds", "Check group, worlds", "Twins flagged, init", "Check group flagged, init", "Twins flagged, bias", "Check group flagged, bias"], rows)


def s10b(P):
    rows = []
    for lb in S10B:
        row = [lab(lb)]
        for st in ("cal", "cons", "rstar", "rfix"):
            if lb in P["B_missing"][st]:
                row.append("–")
                continue
            r = P["B"][st][lb]
            row.append(f"{ex(r['diff'])} {exci(*r['diff_ci'])}")
        rows.append(row)
    return md(["Level", "Calibrated R", "Enlarged R", "Retuned R", "Reduced R"], rows)


def s12(Bk):
    cfgs = ("empirical|nom0.05|pos", "empirical|nom0.10|pos", "empirical|nom0.05|vel", "empirical|nom0.10|vel")
    rows = []
    for lb in S12:
        row = [lab(lb)]
        for c in cfgs:
            r = Bk["configs"][c]["levels"][lb]
            row.append(f"{ex(r['diff'])} {exci(*r['diff_ci'])}")
        rows.append(row)
    return md(["Level", "Position bank, nominal 0.05", "Position bank, nominal 0.10", "Velocity bank, nominal 0.05", "Velocity bank, nominal 0.10"], rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", default=str(ROOT / "results/exp2")); ap.add_argument("--out-dir", default=str(ROOT / "results/recomputed/tables"))
    ap.add_argument("--result", default=None); ap.add_argument("--excess", default=None); ap.add_argument("--bank", default=None); ap.add_argument("--v14", default=None)
    a = ap.parse_args()
    rd = Path(a.results_dir)
    R = json.load(open(a.result or rd / "result_r2.json")); X = json.load(open(a.excess or rd / "posthoc_20261128/excess_flags.json"))
    Bk = json.load(open(a.bank or rd / "posthoc_20261128/bank_flags.json")); P = json.load(open(a.v14 or rd / "posthoc_20261130/posthoc_v14.json"))
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    for name, txt in (("table4", table4(R, X)), ("s4", s4(R)), ("s5", s5(R)), ("s9", s9(R, X)), ("s9b", s9b(P)), ("s9c", s9c(P)), ("s10b", s10b(P)), ("s12", s12(Bk))):
        if txt is None:
            print("skipped", name, "(needs the per-noise-day numbers, which are not released)")
            continue
        (out / f"{name}.md").write_text(txt)
        print("wrote", out / f"{name}.md")


if __name__ == "__main__":
    main()
