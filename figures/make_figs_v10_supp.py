"""Supplement figures S1 (effect size d of the levels) and S3 (estimate 2 against the observed change of the run-average position NIS) of Online Resource 1, drawn from the
result files of Experiment 2.  This file is the program of the earlier version 10 of the figures (it draws nine figures; version 10 of the main-text figures are replaced by
figures/make_figs_v14.py); the two supplement figures that version 14 of Online Resource 1 still uses are the default.

Run:
    python -I figures/make_figs_v10_supp.py [--results-dir results/exp2] [--out-dir figures/out] [--only figS1_effect_sizes,figS3_pred_vs_obs]
Input : <results-dir>/result_r2.json   (every plotted number)
        <results-dir>/report_r2.md     (--report; Fig. S3 cross-checks its plotted values against the printed table of section 8; Fig. S2 reads the error-growth table of
                                        section 8 "H7", which result_r2.json does not contain)
Output: v10_*.{png,pdf} in --out-dir (png 300 dpi).  No per-run file is read; nothing is recomputed from the raw worlds.
Sizes : full width 174 mm, half width 84 mm, text >= 7 pt at final size, no bbox_inches="tight".
"""
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib._mathtext as _mt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np

import argparse

ROOT = Path(__file__).resolve().parents[1]
_ap = argparse.ArgumentParser()
_ap.add_argument("--results-dir", default=str(ROOT / "results/exp2"))
_ap.add_argument("--out-dir", default=str(ROOT / "figures/out"))
_ap.add_argument("--report", default=None, help="report_r2.md (default: <results-dir>/report_r2.md); Fig. S3 cross-checks its plotted values against the printed table")
_ap.add_argument("--only", default="figS1_effect_sizes,figS3_pred_vs_obs")
_args = _ap.parse_args()
RES = Path(_args.results_dir) / "result_r2.json"
REP = Path(_args.report) if _args.report else Path(_args.results_dir) / "report_r2.md"
OUT = Path(_args.out_dir)

# ---------------------------------------------------------------------------------------------------------------------
# The ONE label table (revision_notes_v10 section 2 item 1).  Program code -> manuscript label.  Nothing else in this file
# may print a program name.  ratio = (noise variance used by the filter) / (variance that matches the simulated noise);
# 1 = matched; below 1 = set too small.
# ---------------------------------------------------------------------------------------------------------------------
R_RATIO = {"4": "1/16", "2.5": "1/6.25", "1.5": "1/2.25", "0.5": "4"}      # rscale:v (true sd x v)  ->  R ratio
R_RATIO_NUM = {"4": 1 / 16, "2.5": 1 / 6.25, "1.5": 1 / 2.25, "0.5": 4.0}
FAMILY_NAME = {"delay": "GNSS\u2013IMU delay", "biasdrift": "bias drift", "gap": "IMU gap", "qscale": "Q ratio",
               "rscale": "R ratio", "colorR": "colored R", "lever": "lever arm", "offset": "offset",
               "transpose": "transposed alignment", "yaw90": "heading error 90\u00b0", "biasdrift_late": "bias drift, starts in window"}


def level_label(code):
    """Long label, e.g. 'bias drift k = 16', 'Q ratio 0.1', 'R ratio 1/16'."""
    f, v = code.split(":")
    if f == "delay":
        return "delay 1 ms" if v == "0.001" else f"delay {v} s"
    return {"biasdrift": f"bias drift k = {v}", "biasdrift_late": f"bias drift in window k = {v}", "gap": f"IMU gap {v} s",
            "qscale": f"Q ratio {v}", "rscale": "R ratio " + R_RATIO.get(v, "?"), "colorR": f"colored R {v} s",
            "lever": f"lever arm {v} m", "offset": f"offset {v} m", "transpose": "transposed alignment",
            "yaw90": "heading error 90\u00b0"}[f]


def short_label(code):
    """Short label used inside a panel that already names the family."""
    f, v = code.split(":")
    if f == "rscale":
        return R_RATIO[v]
    if f in ("delay", "gap", "colorR"):
        return "1 ms" if (f == "delay" and v == "0.001") else f"{v} s"
    if f in ("lever", "offset"):
        return f"{v} m"
    if f in ("biasdrift", "biasdrift_late"):
        return f"k = {v}"
    if f == "qscale":
        return v
    return {"transpose": "transp. align.", "yaw90": "heading error 90\u00b0"}[f]


def lvl_value(code):
    """Numeric severity on the axis of Fig. 4 / S5 (Q and R: ratio, small -> large)."""
    f, v = code.split(":")
    return R_RATIO_NUM[v] if f == "rscale" else float(v)


# detector names allowed on figures
DET_NAME = {"a": "position NIS, run mean", "cusum": "position NIS, CUSUM", "du": "velocity NIS, run mean"}

# colour (Okabe-Ito) + marker per error type; offset = same blue as lever arm but hollow
STY = {"delay": ("#009E73", "o"), "biasdrift": ("#E69F00", "s"), "gap": ("#56B4E9", "^"), "qscale": ("#D55E00", "D"),
       "rscale": ("#CC79A7", "v"), "lever": ("#0072B2", "h"), "offset": ("#0072B2", "h"), "colorR": ("#7F7F7F", "P"),
       "transpose": ("#000000", "<"), "yaw90": ("#000000", ">"), "biasdrift_late": ("#E69F00", "s")}
HOLLOW = {"offset"}

# ---------------------------------------------------------------------------------------------------------------------
# style: GPS Solutions, 174 mm / 84 mm wide, 7-10 pt lettering at final size; drawn at final size
# ---------------------------------------------------------------------------------------------------------------------
_mt.SHRINK_FACTOR = 0.9
FONT = "Liberation Sans"
import matplotlib.font_manager as _fm
if FONT not in {f.name for f in _fm.fontManager.ttflist}:
    FONT = "DejaVu Sans"          # fallback when Liberation Sans is not installed
plt.rcParams.update({"font.family": FONT, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic",
                     "mathtext.bf": FONT + ":bold", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "axes.titlesize": 8.5, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 3, "ytick.major.size": 3})
W_FULL, W_COL = 174 / 25.4, 84 / 25.4
MIN_PT = 7.0

D = json.loads(RES.read_text())
ALL_LEVELS = list(D["d"]["cal"].keys())                      # 41 = 38 + delay 1 ms + 2 in-window bias drift
MAIN38 = [c for c in ALL_LEVELS if c not in ("delay:0.001", "biasdrift_late:6", "biasdrift_late:16")]
assert len(ALL_LEVELS) == 41 and len(MAIN38) == 38


def save(fig, name):
    for ext, kw in (("png", {"dpi": 300}), ("pdf", {})):
        fig.savefig(OUT / f"{name}.{ext}", **kw)
    plt.close(fig)
    print("wrote", name)


def check_fontsizes(fig, name):
    """Every text object in the figure must be >= MIN_PT (in the file; the figure is drawn at final size)."""
    bad = []
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_text().strip() and t.get_fontsize() < MIN_PT - 1e-6 and t.get_visible():
            bad.append((t.get_text()[:30], t.get_fontsize()))
    if bad:
        print("  WARNING small text in", name, bad[:5])


def finish(fig, name):
    fig.canvas.draw()
    check_fontsizes(fig, name)
    save(fig, name)


# ---------------------------------------------------------------------------------------------------------------------
# helpers on result_r2.json
# ---------------------------------------------------------------------------------------------------------------------
def dval(c):
    x = D["d"]["cal"][c]
    return x["d_D1"], x["ci_D1"][0], x["ci_D1"][1]


def dcov(c, T):
    x = D["dcov"]["cal"][c][str(T)]
    return x["mean"], x["ci"][0], x["ci"][1]


def share(det, c):
    """flagged share + its own false-alarm rate (threshold from the calibration group, checked on the check group)."""
    if det == "a":
        x = D["det"]["a"][c]
    elif det == "du":
        x = D["det"]["du"][c]
    elif det == "cusum":
        x = D["seq"]["c1|0.02|pos"][c]
    return x["power"], x["fa"]


def sym(ax, which, lin, linscale=0.5):
    (ax.set_xscale if which == "x" else ax.set_yscale)("symlog", linthresh=lin, linscale=linscale, base=10)


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 1  design schematic
# ---------------------------------------------------------------------------------------------------------------------
BLUE, ORANGE, GREEN, PINK, GREY, SKY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#666666", "#56B4E9"


def box(ax, x, y, w, h, text, fc="#F2F2F2", ec="#444444", fs=8, bold=False, ha="center"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.0", fc=fc, ec=ec, lw=0.9))
    tx = x + w / 2 if ha == "center" else x + 1.2
    ax.text(tx, y + h / 2, text, ha=ha, va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.25)


def arrow(ax, x0, y0, x1, y1, color="#333333"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, shrinkA=0, shrinkB=0))


def fig1_design():
    fig, ax = plt.subplots(figsize=(W_FULL, 5.5))
    ax.set_xlim(0, 100); ax.set_ylim(0, 84); ax.axis("off")
    dy = 18
    # a: outage test
    ax.text(0, 64.3 + dy, "a. Outage test on one trajectory (one world = drive \u00d7 seed)", fontsize=9, fontweight="bold", va="center")
    y0, h = 50 + dy, 5
    ax.add_patch(Rectangle((1, y0), 33, h, fc=GREEN, ec="none", alpha=0.85))
    ax.text(17.5, y0 + h / 2, "GNSS updates normal", ha="center", va="center", color="white", fontweight="bold")
    ax.add_patch(Rectangle((34, y0), 40, h, fc="white", ec=ORANGE, hatch="////", lw=1.0))
    ax.text(54, y0 + h / 2, "no GNSS for 60 s (outage)", ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.2))
    ax.plot([34, 34], [y0 - 1.5, y0 + h + 3], color="black", lw=1.2)
    ax.text(34, y0 + h + 4.8, "outage start (every 60 s):\nstate copied", ha="center", va="center")
    for T, xx in ((10, 34 + 40 * 10 / 60), (30, 34 + 40 * 30 / 60)):
        ax.plot([xx, xx], [y0 - 1.5, y0], color=BLUE, lw=1.4)
        ax.text(xx, y0 - 3.3, f"T = {T} s", ha="center", va="center", color=BLUE, fontweight="bold")
    ax.annotate("", xy=(74, y0 - 7), xytext=(34, y0 - 7), arrowprops=dict(arrowstyle="->", color=GREY, lw=0.8))
    ax.text(54, y0 - 8.6, "time since outage start", ha="center", va="center", color=GREY)
    box(ax, 78, 45 + dy, 21, 13, "At T = 10 s and 30 s:\nNEES$_T$ $\\leq$ 5.991 ?\n(inside 95% region)\n$\\rightarrow$ coverage $c_T$", fc="#E8F1F8", ec=BLUE)
    arrow(ax, 74, 52.5 + dy, 78, 52.5 + dy)
    # b: paired coverage change
    ax.text(0, 36.5 + dy, "b. Paired coverage change (same world, same noise)", fontsize=9, fontweight="bold", va="center")
    box(ax, 1, 25.5 + dy, 25, 7, "Fault run\n(one level of one error type)", fc="#FBE9DD", ec=ORANGE)
    box(ax, 1, 16 + dy, 25, 7, "Baseline run\n(same world, no fault)", fc="#E4F4EE", ec=GREEN)
    box(ax, 33, 19.5 + dy, 27, 9, "$\\Delta_T = c_T$(fault) $-$ $c_T$(baseline)\naveraged over 6 seeds,\nthen 17 drives")
    arrow(ax, 26, 29 + dy, 33, 25.5 + dy); arrow(ax, 26, 19.5 + dy, 33, 22.5 + dy)
    box(ax, 71, 19.5 + dy, 28, 9, "Harmful at T if\n$\\Delta_T \\leq -0.10$", fc="#FBE9DD", ec=ORANGE, bold=True)
    arrow(ax, 60, 24 + dy, 71, 24 + dy)
    # c: two questions about position NIS
    ax.text(0, 29.5, "c. Two questions about the position NIS (per run, fault-free runs as the yardstick)", fontsize=9, fontweight="bold", va="center")
    box(ax, 1, 7.5, 24, 14, "Position NIS\n(run mean over the\nmonitoring window)", fc="#E8F1F8", ec=BLUE)
    box(ax, 33, 14.2, 34, 12.6,
        "1. How far does the run mean move?\n$d$ = paired change in run-mean NIS\n\u00f7 SD of run means across\nfault-free runs", fc="#F2F2F2")
    box(ax, 33, 0.8, 34, 10.6,
        "2. Does a fixed-threshold check\nflag the single run? Threshold from\na separate set of fault-free runs", fc="#F2F2F2")
    box(ax, 74, 15.5, 25, 10, "small: the 95% interval\nof $d$ lies within \u00b10.2", fc="#E4F4EE", ec=GREEN)
    box(ax, 74, 2.1, 25, 8, "flagged share of runs,\nread against the false-\nalarm rate", fc="#FBE9DD", ec=ORANGE)
    arrow(ax, 25, 16.5, 33, 20.5); arrow(ax, 25, 12.5, 33, 6.1)
    arrow(ax, 67, 20.5, 74, 20.5); arrow(ax, 67, 6.1, 74, 6.1)
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)
    finish(fig, "v10_fig1_design")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 2  harm against shift
# ---------------------------------------------------------------------------------------------------------------------
LINES2 = [  # name, style key, levels light -> heavy, labelled level(s)
    ("delay", "delay", ["delay:0.1", "delay:0.2", "delay:0.3", "delay:0.5"]),
    ("biasdrift", "biasdrift", ["biasdrift:1", "biasdrift:3", "biasdrift:6", "biasdrift:16"]),
    ("gap", "gap", ["gap:0.5", "gap:1", "gap:2", "gap:4"]),
    ("qs", "qscale", ["qscale:0.3", "qscale:0.1"]),
    ("ql", "qscale", ["qscale:3", "qscale:10"]),
    ("rs", "rscale", ["rscale:1.5", "rscale:2.5", "rscale:4"]),
    ("rl", "rscale", ["rscale:0.5"]),
    ("lever", "lever", ["lever:0.5", "lever:1", "lever:2", "lever:4", "lever:8", "lever:16"]),
    ("offset", "offset", ["offset:0.5", "offset:1", "offset:2", "offset:4", "offset:8", "offset:16"]),
    ("colorR", "colorR", ["colorR:5", "colorR:15", "colorR:45", "colorR:120"]),
    ("tr", "transpose", ["transpose:1"]),
    ("yaw", "yaw90", ["yaw90:1"]),
]
# label positions (data coordinates; text x, text y, ha); a thin leader joins each label to its marker
LAB2 = {
    10: {"delay:0.5": (-0.33, -0.25, "right"), "gap:4": (-0.33, -0.33, "right"), "biasdrift:16": (-0.33, -0.7625, "right"),
         "offset:16": (-0.33, -0.87, "right"), "transpose:1": (-0.33, -0.135, "right"), "yaw90:1": (-0.33, -0.192, "right"),
         "qscale:0.1": (1.2, -0.935, "center"), "qscale:10": (-0.2, 0.165, "center"), "rscale:4": (-0.9, 0.12, "center"),
         "rscale:0.5": (-0.9, 0.12, "center"), "lever:16": (9, -0.86, "left"), "colorR:120": (1.0, 0.075, "left")},
    30: {"delay:0.5": (-0.33, -0.235, "right"), "gap:4": (-0.33, -0.462, "right"), "biasdrift:16": (-0.33, -0.863, "right"),
         "offset:16": (-0.33, -0.055, "right"), "transpose:1": (-0.33, -0.135, "right"), "yaw90:1": (-0.33, -0.375, "right"),
         "qscale:0.1": (1.2, -0.935, "center"), "qscale:10": (-0.2, 0.165, "center"), "rscale:0.5": (-0.9, 0.12, "center"),
         "lever:16": (8.5, -0.038, "left"), "colorR:120": (1.0, 0.075, "left")},
}
LAB2[10]["rscale:4"] = (27, -0.70, "left")
LAB2[30]["rscale:4"] = (22, -0.50, "center")
LAB2[10]["rscale:0.5"] = (-3.0, 0.125, "center")
LAB2[30]["rscale:0.5"] = (-3.0, 0.125, "center")


def fig2_harm_vs_shift():
    fig, axs = plt.subplots(1, 2, figsize=(W_FULL, 3.35), sharey=True, sharex=True, constrained_layout=True)
    LIN = 0.1
    for ax, T in zip(axs, (10, 30)):
        sym(ax, "x", LIN, 0.7)
        ax.set_xlim(-300, 80)
        ax.set_ylim(-0.97, 0.19)
        # harmful-but-small corner
        ax.add_patch(Rectangle((-0.2, -1.2), 0.4, 1.1, fc="#E3E3E3", ec="none", zorder=0))
        ax.axhline(-0.10, color="#444444", lw=0.7, ls=(0, (4, 2)), zorder=1)
        ax.axvline(0, color="#BBBBBB", lw=0.5, zorder=0)
        for name, sty, lv in LINES2:
            col, mk = STY[sty]
            xs = [dval(c)[0] for c in lv]; ys = [dcov(c, T)[0] for c in lv]
            if len(lv) > 1:
                ax.plot(xs, ys, "-", color=col, lw=0.8, alpha=0.85, zorder=2)
            for c, x, y in zip(lv, xs, ys):
                heavy = c == lv[-1]
                hollow = sty in HOLLOW
                ax.plot([x], [y], mk, ms=4.6 if heavy else 3.4, mfc="white" if hollow else col, mec=col, mew=0.9, zorder=3)
        # labels: heaviest level of each line
        for name, sty, lv in LINES2:
            c = lv[-1]
            x, y = dval(c)[0], dcov(c, T)[0]
            tx, ty, ha = LAB2[T][c]
            ax.annotate(level_label(c), (x, y), xytext=(tx, ty), textcoords="data", ha=ha, va="center", fontsize=7.5,
                        color="#222222", zorder=4,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color="#888888", shrinkA=1.5, shrinkB=3,
                                        relpos={"right": (1, 0.5), "left": (0, 0.5), "center": (0.5, 0.0 if ty > y else 1.0)}[ha]))
        ax.set_title(f"T = {T} s", loc="left", fontweight="bold")
        ax.set_xticks([-3, -1, -0.2, 0, 0.2, 1, 10, 30]); ax.set_xticklabels(["\u22123", "\u22121", "\u22120.2", "0", "0.2", "1", "10", "30"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("NIS shift $d$ (symmetric log axis)")
    axs[0].set_ylabel("coverage change $\\Delta_T$")
    H = [Rectangle((0, 0), 1, 1, fc="#E3E3E3", ec="none", label="|d| \u2264 0.2 and \u0394 \u2264 \u22120.10"),
         Line2D([], [], color="#444444", lw=0.7, ls=(0, (4, 2)), label="harm criterion \u0394 = \u22120.10"),
         Line2D([], [], color="#555555", lw=0.8, marker="o", ms=3.5, label="one error type, lightest to heaviest level"),
         Line2D([], [], color="#0072B2", lw=0, marker="h", ms=5, mfc="white", mew=0.9, label="hollow: offset (shift exactly zero by construction)")]
    fig.legend(handles=H, loc="outside lower center", ncol=2, frameon=False, columnspacing=2.0, handletextpad=0.5, fontsize=7.5)
    finish(fig, "v10_fig2_harm_vs_shift")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 3  position-level errors
# ---------------------------------------------------------------------------------------------------------------------
def fig3_position_level():
    fig, axs = plt.subplots(1, 2, figsize=(W_FULL, 2.9), sharey=True, constrained_layout=True)
    for ax, fam, ttl in zip(axs, ("lever", "offset"), ("lever arm error", "constant position offset")):
        col, mk = STY[fam]
        lv = [c for c in MAIN38 if c.startswith(fam + ":")]
        xs = [float(c.split(":")[1]) for c in lv]
        for T, ls, lab in ((10, "-", "T = 10 s"), (30, (0, (1, 1.6)), "T = 30 s")):
            m = np.array([dcov(c, T)[0] for c in lv]); lo = np.array([dcov(c, T)[1] for c in lv]); hi = np.array([dcov(c, T)[2] for c in lv])
            ax.fill_between(xs, lo, hi, color=col, alpha=0.16, lw=0)
            ax.plot(xs, m, ls=ls, color=col, lw=1.1, marker=mk, ms=4.2, mfc="white" if fam in HOLLOW else col, mec=col, mew=0.9)
            ax.annotate(lab, (16, 0.035) if T == 30 else (16, -0.45), ha="right", va="center", fontsize=7.5, color=col)
        ax.axhline(-0.10, color="#444444", lw=0.7, ls=(0, (4, 2)))
        ax.set_xscale("log")
        ax.set_xticks(xs); ax.set_xticklabels([f"{x:g}" for x in xs]); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("error size (m)")
        ax.set_title(ttl, loc="left", fontweight="bold")
        ax.set_ylim(-0.97, 0.12)
    axs[0].set_ylabel("coverage change $\\Delta_T$")
    axs[0].text(0.5, -0.12, "harm criterion \u0394 = \u22120.10", fontsize=7.5, va="top", color="#444444")
    finish(fig, "v10_fig3_position_level")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. 4 and S5  flagged share against severity
# ---------------------------------------------------------------------------------------------------------------------
DET_STY = {"a": ("#0072B2", "o", "-"), "cusum": ("#E69F00", "s", (0, (4, 1.5))), "du": ("#000000", "^", (0, (1, 1.5)))}


def flagged_panel(ax, title, xlabel, levels, xticklabels=None, categorical=False, log=True):
    xs = np.arange(len(levels), dtype=float) if categorical else np.array([lvl_value(c) for c in levels])
    fas = []
    for k, (det, (col, mk, ls)) in enumerate(DET_STY.items()):
        vals = [share(det, c) for c in levels]
        ys = [v[0] for v in vals]; fas += [v[1] for v in vals]
        ax.plot(xs + (0.14 * (k - 1) if categorical else 0), ys, ls=("none" if categorical else ls), color=col, marker=mk, ms=4, lw=1.0, mfc=col, mec=col if det != "du" else "black",
                clip_on=False)
    ax.axhspan(min(fas), max(fas), color="#BBBBBB", alpha=0.55, lw=0, zorder=0)
    ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    if categorical:
        ax.set_xticks(xs); ax.set_xticklabels(xticklabels); ax.set_xlim(-0.5, len(levels) - 0.5)
    else:
        ax.set_xscale("log")
        ax.set_xticks(xs); ax.set_xticklabels(xticklabels if xticklabels else [f"{x:g}" for x in xs])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        lo, hi = xs.min(), xs.max()
        ax.set_xlim(lo / (hi / lo) ** 0.07, hi * (hi / lo) ** 0.07)
    ax.set_xlabel(xlabel); ax.set_title(title, loc="left", fontweight="bold")
    return min(fas), max(fas)


def legend_flagged(fig, with_ref=True):
    H = [Line2D([], [], color=c, marker=m, ls=ls if ls != "none" else "-", ms=4, lw=1.0, mfc=c, mec="black" if k == "du" else c, label=DET_NAME[k])
         for k, (c, m, ls) in DET_STY.items()]
    H.append(Rectangle((0, 0), 1, 1, fc="#BBBBBB", alpha=0.55, ec="none", label="false-alarm rate of these checks"))
    fig.legend(handles=H, loc="lower center", ncol=4, frameon=False, columnspacing=1.6, handletextpad=0.5)


def fig4_flagged_share():
    fig, axs = plt.subplots(2, 3, figsize=(W_FULL, 4.3), sharey=True)
    P = [
        ("GNSS\u2013IMU delay", "delay (s)", ["delay:0.1", "delay:0.2", "delay:0.3", "delay:0.5"], None),
        ("bias drift", "bias drift rate k", ["biasdrift:1", "biasdrift:3", "biasdrift:6", "biasdrift:16"], None),
        ("IMU gap", "gap length (s)", ["gap:0.5", "gap:1", "gap:2", "gap:4"], None),
        ("process noise Q", "Q ratio (too small \u2192 too large)", ["qscale:0.1", "qscale:0.3", "qscale:3", "qscale:10"], None),
        ("lever arm", "lever arm (m)", [f"lever:{v}" for v in ("0.5", "1", "2", "4", "8", "16")], None),
        ("constant offset", "offset (m)", [f"offset:{v}" for v in ("0.5", "1", "2", "4", "8", "16")], None),
    ]
    for ax, (t, xl, lv, xt) in zip(axs.flat, P):
        flagged_panel(ax, t, xl, lv, xt)
    for ax in axs[:, 1:].flat:
        ax.tick_params(labelleft=False)
    for ax in axs[:, 0]:
        ax.set_ylabel("share of runs flagged")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.95, bottom=0.17, wspace=0.08, hspace=0.50)
    legend_flagged(fig)
    finish(fig, "v10_fig4_flagged_share")


def figS5_flagged_other():
    fig, axs = plt.subplots(1, 3, figsize=(W_FULL, 2.9), sharey=True, gridspec_kw={"width_ratios": [1, 1, 0.8]})
    cl = [f"colorR:{v}" for v in ("5", "15", "45", "120")]
    rr = [f"rscale:{v}" for v in ("4", "2.5", "1.5", "0.5")]
    flagged_panel(axs[0], "colored R", "correlation time (s)", cl)
    flagged_panel(axs[1], "measurement noise R", "R ratio (too small \u2192 too large)", rr, xticklabels=["1/16", "1/6.25", "1/2.25", "4"])
    flagged_panel(axs[2], "binary errors", "", ["transpose:1", "yaw90:1"], categorical=True, xticklabels=["transposed\nalignment", "heading\nerror 90\u00b0"])
    for a in axs[1:]:
        a.tick_params(labelleft=False)
    axs[0].set_ylabel("share of runs flagged")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.9, bottom=0.27, wspace=0.08)
    legend_flagged(fig)
    finish(fig, "v10_figS5_flagged_share_other")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. S1  all effect sizes
# ---------------------------------------------------------------------------------------------------------------------
GROUPS_S1 = [
    ("GNSS\u2013IMU delay", ["delay:0.1", "delay:0.2", "delay:0.3", "delay:0.5"]),
    ("bias drift", ["biasdrift:1", "biasdrift:3", "biasdrift:6", "biasdrift:16"]),
    ("IMU gap", ["gap:0.5", "gap:1", "gap:2", "gap:4"]),
    ("Q ratio (small \u2192 large)", ["qscale:0.1", "qscale:0.3", "qscale:3", "qscale:10"]),
    ("R ratio (small \u2192 large)", ["rscale:4", "rscale:2.5", "rscale:1.5", "rscale:0.5"]),
    ("colored R", ["colorR:5", "colorR:15", "colorR:45", "colorR:120"]),
    ("lever arm", [f"lever:{v}" for v in ("0.5", "1", "2", "4", "8", "16")]),
    ("constant offset", [f"offset:{v}" for v in ("0.5", "1", "2", "4", "8", "16")]),
    ("binary errors", ["transpose:1", "yaw90:1"]),
    ("added in Run 2", ["delay:0.001", "biasdrift_late:6", "biasdrift_late:16"]),
]


def figS1_effect_sizes():
    nrows = sum(len(g[1]) + 1 for g in GROUPS_S1)
    fig, ax = plt.subplots(figsize=(W_FULL, 8.7))
    sym(ax, "x", 0.1, 0.55)
    ax.set_xlim(-5, 60)
    y = 0; ylab = []; yt = []; hdr = []
    pos = {}
    for gname, lv in GROUPS_S1:
        hdr.append((y, gname)); y += 1
        for c in lv:
            pos[c] = y; yt.append(y); ylab.append(level_label(c) if not gname.startswith("added") else level_label(c)); y += 1
    ax.axvspan(-0.2, 0.2, color="#E3E3E3", lw=0, zorder=0)
    ax.axvline(0, color="#BBBBBB", lw=0.5, zorder=0)
    off = 0.24
    for c, yy in pos.items():
        x = D["d"]["cal"][c]
        d1, d1lo, d1hi = x["d_D1"], x["ci_D1"][0], x["ci_D1"][1]
        d2, d2lo, d2hi = x["d_D2"], x["ci_D2"][0], x["ci_D2"][1]
        d3 = x["D3"]["dz"]
        ax.plot([d1lo, d1hi], [yy - off] * 2, color="#0072B2", lw=0.9, solid_capstyle="butt")
        ax.plot([d1], [yy - off], "o", color="#0072B2", ms=3.6)
        ax.plot([d2lo, d2hi], [yy] * 2, color="#D55E00", lw=0.9, solid_capstyle="butt")
        ax.plot([d2], [yy], "s", color="#D55E00", ms=3.4)
        ax.plot([d3], [yy + off], "D", mfc="white", mec="#222222", mew=0.8, ms=3.4)
    for yy, g in hdr:
        ax.text(-0.012, yy, g, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold", fontsize=8)
    ax.set_yticks(yt); ax.set_yticklabels(ylab); ax.set_ylim(nrows - 0.3, -0.8)
    for t in ax.get_yticklabels():
        t.set_fontsize(7.5)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xticks([-3, -1, -0.2, 0, 0.2, 1, 3, 10, 30]); ax.set_xticklabels(["\u22123", "\u22121", "\u22120.2", "0", "0.2", "1", "3", "10", "30"])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("NIS shift in units of each denominator (symmetric log axis); shaded band: |d| \u2264 0.2")
    H = [Line2D([], [], color="#0072B2", marker="o", ms=3.6, lw=0.9, label="$d$ with D1: all noise days mixed (95% interval)"),
         Line2D([], [], color="#D55E00", marker="s", ms=3.4, lw=0.9, label="$d$ with D2: within the same noise day (95% interval)"),
         Line2D([], [], color="none", marker="D", mfc="white", mec="#222222", ms=3.4, label="dz: mean \u00f7 SD of the paired differences across worlds (no interval)")]
    fig.legend(handles=H, loc="upper center", bbox_to_anchor=(0.6, 1.0), ncol=1, frameon=False, handletextpad=0.5)
    fig.subplots_adjust(left=0.215, right=0.985, top=0.935, bottom=0.05)
    finish(fig, "v10_figS1_effect_sizes")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. S2  error growth (the only figure that needs report_r2.md: the H7 table is not in result_r2.json)
# ---------------------------------------------------------------------------------------------------------------------
def parse_h7():
    lines = REP.read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("### H7 (descriptive"))
    Ts = [1, 2, 5, 10, 20, 30, 45, 60]
    out = {}
    for l in lines[i + 3:]:
        if not l.startswith("|"):
            break
        cells = [c.strip() for c in l.strip().strip("|").split("|")]
        lvl = cells[0]
        if lvl == "level" or set(lvl) <= {"-"}:
            continue
        meds = []
        for c in cells[2:10]:
            m = re.search(r"\(med ([-+]?\d+\.\d+)\)", c)
            meds.append(float(m.group(1)) if m else float("nan"))
        out[lvl] = dict(zip(Ts, meds))
    return out


PANELS_S2 = [
    ("GNSS\u2013IMU delay", "delay", ["delay:0.1", "delay:0.2", "delay:0.3", "delay:0.5"]),
    ("bias drift", "biasdrift", ["biasdrift:1", "biasdrift:3", "biasdrift:6", "biasdrift:16"]),
    ("IMU gap", "gap", ["gap:0.5", "gap:1", "gap:2", "gap:4"]),
    ("process noise Q", "qscale", ["qscale:0.1", "qscale:0.3", "qscale:3", "qscale:10"]),
    ("measurement noise R", "rscale", ["rscale:4", "rscale:2.5", "rscale:1.5", "rscale:0.5"]),
    ("colored R", "colorR", ["colorR:5", "colorR:15", "colorR:45", "colorR:120"]),
    ("lever arm", "lever", [f"lever:{v}" for v in ("0.5", "1", "2", "4", "8", "16")]),
    ("constant offset", "offset", [f"offset:{v}" for v in ("0.5", "1", "2", "4", "8", "16")]),
    ("binary errors", "transpose", ["transpose:1", "yaw90:1"]),
]


def shade(col, k, n):
    """k-th of n shades of col, light -> dark."""
    rgb = np.array(matplotlib.colors.to_rgb(col))
    f = 0.35 + 0.65 * (k / max(n - 1, 1))
    return tuple(1 - (1 - rgb) * f)


def figS2_growth():
    H7 = parse_h7()
    missing = [c for _, _, lv in PANELS_S2 for c in lv if c not in H7]
    assert not missing, missing
    fig, axs = plt.subplots(3, 3, figsize=(W_FULL, 7.6), sharex=True)
    Ts = [1, 2, 5, 10, 20, 30, 45, 60]
    for ax, (ttl, sty, lv) in zip(axs.flat, PANELS_S2):
        # two-sided families (Q, R): too-small side solid, too-large side dashed; shade light -> dark by severity within a side
        def side(c):
            f, v = c.split(":")
            return "large" if (f == "qscale" and float(v) > 1) or (f == "rscale" and v == "0.5") else "small"
        allv = []
        for c in lv:
            fam = c.split(":")[0]
            col, mk = STY[fam]
            if ttl == "binary errors":
                col = "#000000" if fam == "transpose" else "#666666"
            same = [x for x in lv if side(x) == side(c)]
            order = sorted(same, key=lambda x: abs(np.log(lvl_value(x))) if fam in ("qscale", "rscale") else float(x.split(":")[1]))
            ccol = shade(col, order.index(c), len(order)) if len(same) > 1 else col
            y = [H7[c][T] for T in Ts]
            allv += y
            ax.plot(Ts, y, ls="--" if side(c) == "large" else "-", marker=mk, ms=3.2, lw=0.9, color=ccol,
                    mfc="white" if fam in HOLLOW else ccol, mec=ccol, mew=0.7,
                    label=short_label(c) if ttl != "binary errors" else level_label(c))
        ax.set_xscale("log")
        top = 10 ** (np.ceil(np.log10(max(allv))) + (1 if sty in ("lever", "offset") else 0)); mn = min(allv)
        bot = 0.0 if mn >= 0 else -(10 ** np.ceil(np.log10(-mn)))
        bot = min(bot, -1.0) if mn < 0 else -0.45
        sym(ax, "y", 1.0, 0.4)
        ax.set_ylim(bot, top)
        ticks = [t for t in (-100, -10, -1, 0, 1, 10, 100, 1e3, 1e4, 1e5) if bot <= t <= top]
        names = {-100: "\u2212100", -10: "\u221210", -1: "\u22121", 0: "0", 1: "1", 10: "10", 100: "100", 1e3: "10$^3$", 1e4: "10$^4$", 1e5: "10$^5$"}
        ax.set_yticks(ticks); ax.set_yticklabels([names[t] for t in ticks])
        ax.set_xticks([1, 2, 5, 10, 30, 60]); ax.set_xticklabels(["1", "2", "5", "10", "30", "60"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.axhline(0, color="#BBBBBB", lw=0.5, zorder=0)
        ax.set_title(ttl, loc="left", fontweight="bold")
        ax.legend(loc="upper left", frameon=False, handlelength=1.8, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.2, fontsize=7,
                  ncol=2 if len(lv) > 4 else 1, columnspacing=1.0)
    for ax in axs[2]:
        ax.set_xlabel("outage length T (s)")
    for ax in axs[:, 0]:
        ax.set_ylabel("added squared error (m$^2$)")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.965, bottom=0.06, wspace=0.28, hspace=0.30)
    finish(fig, "v10_figS2_growth")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. S3  accounting estimate against measurement
# ---------------------------------------------------------------------------------------------------------------------
def figS3_pred_vs_obs():
    rep = REP.read_text()
    fig, ax = plt.subplots(figsize=(W_FULL * 0.62, 4.3))
    lin = 0.03
    sym(ax, "x", lin, 1.0); sym(ax, "y", lin, 1.0)
    pts = []
    for c in MAIN38:
        m = D["mech"]["level"][c]
        obs = m["obs"]; pred = obs + m["pred2"]["diff"]        # diff = pred - obs (checked below against report section 8)
        pts.append((c, pred, obs, m["pred2"]["agree"]))
        # cross-check with the printed Pred-2 of report_r2.md section 8 (3 decimals)
        row = re.search(r"^\| " + re.escape(c) + r" \| ([+-]\d+\.\d+) \| [\d.]+ \| [+-]\d+\.\d+ \| [^|]+ \| ([+-]\d+\.\d+) \|", rep, re.M)
        assert row and abs(float(row.group(2)) - pred) < 6e-4 and abs(float(row.group(1)) - obs) < 6e-4, (c, row and row.groups(), pred, obs)
    lim = (-0.25, 70)
    ax.plot(lim, lim, color="#444444", lw=0.8, zorder=1)
    ax.text(25, 45, "y = x", fontsize=7.5, color="#444444", ha="right", va="center")
    labels = {"qscale:10": (8, -4, "left"), "rscale:2.5": (-6, 5, "right"), "rscale:4": (-6, 5, "right"),
              "colorR:5": (6, 2, "left"), "colorR:15": (6, 2, "left"), "colorR:45": (6, 2, "left"), "colorR:120": (6, 2, "left")}
    for c, pr, ob, ag in pts:
        col, mk = STY[c.split(":")[0]]
        if ag:
            ax.plot([pr], [ob], mk, ms=4, mfc="white" if c.startswith("offset") else col, mec=col, mew=0.8, zorder=3)
        else:
            ax.plot([pr], [ob], "X", ms=7, mfc=col, mec="black", mew=0.8, zorder=4)
            dx, dyy, ha = labels[c]
            ax.annotate(level_label(c) if not c.startswith("colorR") else short_label(c), (pr, ob), xytext=(dx, dyy), textcoords="offset points", fontsize=7.5, ha=ha, va="center")
    assert sorted(c for c, _, _, ag in pts if not ag) == sorted(labels), [c for c, _, _, ag in pts if not ag]
    ax.set_xlim(lim); ax.set_ylim(lim)
    ticks = [-0.1, 0, 0.1, 1, 10]
    ax.text(11, 1.9, "colored R", fontsize=7.5, ha="left", va="center")
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    lab = ["\u22120.1", "0", "0.1", "1", "10"]
    ax.set_xticklabels(lab); ax.set_yticklabels(lab)
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel("one-second accounting estimate of the run-mean NIS change\n(NIS units; symmetric log axis)")
    ax.set_ylabel("measured run-mean NIS change (NIS units)")
    H = [Line2D([], [], ls="none", marker="o", color="#555555", ms=4, label="estimate agrees with the measurement"),
         Line2D([], [], ls="none", marker="X", mfc="#BBBBBB", mec="black", ms=7, label="does not agree")]
    ax.legend(handles=H, loc="lower right", frameon=False)
    FAMS = [("delay", "GNSS\u2013IMU delay"), ("biasdrift", "bias drift"), ("gap", "IMU gap"), ("qscale", "Q ratio"), ("rscale", "R ratio"),
            ("lever", "lever arm"), ("offset", "offset"), ("colorR", "colored R"), ("transpose", "transposed alignment"), ("yaw90", "heading error 90\u00b0")]
    H2 = [Line2D([], [], ls="none", marker=STY[f][1], ms=4, mfc="white" if f in HOLLOW else STY[f][0], mec=STY[f][0], label=n) for f, n in FAMS]
    leg2 = ax.legend(handles=H2, loc="upper left", frameon=False, ncol=2, columnspacing=1.0, handletextpad=0.3, labelspacing=0.2, fontsize=7)
    ax.add_artist(leg2)
    ax.legend(handles=H, loc="lower right", frameon=False)
    fig.subplots_adjust(left=0.115, right=0.985, top=0.985, bottom=0.14)
    finish(fig, "v10_figS3_pred_vs_obs")


# ---------------------------------------------------------------------------------------------------------------------
# Fig. S4  classification stability (simplified)
# ---------------------------------------------------------------------------------------------------------------------
CLS_COL = {"harmful & invisible": "#D55E00", "harmful & visible": "#E69F00", "not harmful & invisible": "#BDBDBD",
           "not harmful & visible": "#56B4E9"}
CLS_TXT = {"harmful & invisible": "harmful, not flagged", "harmful & visible": "harmful, flagged",
           "not harmful & invisible": "not harmful, not flagged", "not harmful & visible": "not harmful, flagged"}
ROWS_S4 = [
    ("GNSS\u2013IMU delay", ["delay:0.1", "delay:0.2", "delay:0.3", "delay:0.5"]),
    ("IMU gap", ["gap:0.5", "gap:1", "gap:2", "gap:4"]),
    ("bias drift", ["biasdrift:1", "biasdrift:3", "biasdrift:6", "biasdrift:16"]),
    ("Q ratio, too small", ["qscale:0.3", "qscale:0.1"]),
    ("Q ratio, too large", ["qscale:3", "qscale:10"]),
    ("R ratio, too small", ["rscale:1.5", "rscale:2.5", "rscale:4"]),
    ("R ratio, too large", ["rscale:0.5"]),
    ("colored R", ["colorR:5", "colorR:15", "colorR:45", "colorR:120"]),
    ("lever arm", [f"lever:{v}" for v in ("0.5", "1", "2", "4", "8", "16")]),
    ("offset", [f"offset:{v}" for v in ("0.5", "1", "2", "4", "8", "16")]),
    ("binary errors", ["transpose:1", "yaw90:1"]),
]


def figS4_stability():
    per = D["P"]["P6"]["per"]
    n_cases = sum(len(r[1]) for r in ROWS_S4) * 2
    assert n_cases == 76 == len(per)
    cw, ch, x0, gap = 0.44, 0.30, 1.2, 0.22
    ncol = 6
    W = W_FULL
    hdr = 0.45
    legh = 1.05
    H = hdr + len(ROWS_S4) * ch + legh
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
    n_stable = 0
    for ti, T in enumerate((10, 30)):
        xo = x0 + ti * (ncol * cw + gap)
        ax.text(xo, 0.2, f"T = {T} s", fontsize=9, fontweight="bold", va="center")
        for ri, (fname, lv) in enumerate(ROWS_S4):
            y = hdr + ri * ch
            if ti == 0:
                ax.text(x0 - 0.07, y + ch / 2, fname, ha="right", va="center")
            for ci, c in enumerate(lv):
                cls, n, tot, st = per[f"{c}@T{T}"]
                assert (st == "stable") == (n == tot == 18)
                x = xo + ci * cw
                lab = level_label(c).replace(" ", "\n", 1) if fname == "binary errors" else short_label(c)
                wid = cw
                if fname == "binary errors":
                    x = xo + ci * 2 * cw; wid = 2 * cw
                if st == "stable":
                    n_stable += 1
                    ax.add_patch(Rectangle((x + 0.015, y + 0.015), wid - 0.03, ch - 0.03, fc=CLS_COL[cls], ec="none"))
                    ax.text(x + wid / 2, y + ch / 2, lab, ha="center", va="center", fontsize=7.5,
                            color="white" if cls in ("harmful & invisible",) else "black")
                else:
                    ax.add_patch(Rectangle((x + 0.02, y + 0.02), wid - 0.04, ch - 0.04, fc="white", ec="#666666", lw=0.8, ls=(0, (2.5, 1.8))))
                    ax.text(x + wid / 2, y + ch / 2, lab, ha="center", va="center", fontsize=7.5, color="#444444")
    assert n_stable == D["P"]["P6"]["n_stable"] == 48
    ly = hdr + len(ROWS_S4) * ch + 0.14
    present = [c for c in CLS_COL if any(v[0] == c and v[3] == "stable" for v in per.values())]
    for k, cls in enumerate(present):
        xx, yy = 0.15 + (k % 2) * 2.3, ly + (k // 2) * 0.24
        ax.add_patch(Rectangle((xx, yy), 0.2, 0.16, fc=CLS_COL[cls], ec="none"))
        ax.text(xx + 0.27, yy + 0.08, CLS_TXT[cls], va="center")
    yy = ly + 0.48
    ax.add_patch(Rectangle((0.15, yy), 0.2, 0.16, fc="white", ec="#666666", lw=0.8, ls=(0, (2.5, 1.8))))
    ax.text(0.42, yy + 0.08, "left blank: the class changes among the 18 cut-off settings (unstable)", va="center")
    ax.text(0.15, yy + 0.38, "flagged: the paired position NIS check (thresholds as in Run 1) detects the fault at power \u2265 0.4 in the main setting; harmful: \u0394$_T$ \u2264 \u22120.10",
            va="center", fontsize=7.5, color="#444444")
    finish(fig, "v10_figS4_stability")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name in _args.only.split(","):
        globals()[name]()


if __name__ == "__main__":
    main()
