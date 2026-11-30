"""Four main-text figures (Fig. 1 to 4) and one supplement figure (Fig. S2) of the article (version 14), drawn from the result files of Experiment 2 (no simulation, no new experiment).

Run (one command draws every figure; needs matplotlib >= 3.7 for the "outside" legends; the font is Liberation Sans, a fallback font is used if it is missing):
    python -I figures/make_figs_v14.py [--results-dir results/exp2] [--out-dir figures/out]
Inputs (under --results-dir; point it at results/recomputed to draw from the recomputed files, see README):
  result_r2.json                      Experiment 2 main result; Fig. 2b, Fig. 4, Fig. S2 and the y values of Fig. 2a
      keys: d.cal[level].d_D1 (NIS shift d, denominator D1)
            dcov.cal[level][T].mean / .ci   (coverage change, 95% interval over the 17 trajectories)
            det.a / det.b [level].power, .fa   (flagged share and false-alarm rate: position run mean; paired position check)
            det_set.{cons,rstar,rfix}[level].a / .fa_a   (position run-mean check under enlarged, retuned, reduced R)
  posthoc_20261128/excess_flags.json  (post hoc analysis, made after the Experiment 2 results were seen)
      keys: detectors.{a,c1,c3_60,du}.rows[level].{diff, diff_ci}  = excess flagged share (fault world minus twin) and its 95% paired-resampling interval.
            a = position run mean, c1 = position CUSUM, c3_60 = position window maximum (N = 60), du = velocity run mean.
Fig. 5 of the article (the classes of nine levels in Experiments 2 and 3) is not drawn here: it is a picture of Table S18 of Online Resource 1, and the values of Experiment 3
are not part of this repository.
Output: v14_*.{png,pdf} in --out-dir (png 300 dpi, pdf vector with embedded fonts) and nothing else.
Sizes : full width 174 mm; every text >= 7 pt at final size; no bbox_inches="tight".
Every plotted number comes from the files above.  The literal numbers in this file are the rule constants (-0.10 harm bound, +-0.2 small-shift bound, 0.4 flagged-share
bound, T = 10 and 30 s) and the R-setting factors named in the text of the R-setting table (variance x 4, position and velocity R x 0.55) and the Fig. 1 schematic
(NEES 5.991 = chi-square 95%, 2 dof).
"""
import json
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
_args = _ap.parse_args()
RES2 = Path(_args.results_dir) / "result_r2.json"
RESX = Path(_args.results_dir) / "posthoc_20261128/excess_flags.json"
OUT = Path(_args.out_dir)

HARM = -0.10     # harm bound (coverage change)
SMALL = 0.2      # "small shift" bound on |d|
FLAG = 0.4       # flagged-share bound

R_RATIO = {"4": "1/16", "2.5": "1/6.25", "1.5": "1/2.25", "0.5": "4"}   # program rscale:v -> R ratio shown in the paper


def level_label(code):
    f, v = code.split(":")
    if f == "delay":
        return f"delay {v} s"
    return {"biasdrift": f"bias drift k = {v}", "gap": f"IMU gap {v} s", "qscale": f"Q ratio {v}",
            "rscale": "R ratio " + R_RATIO.get(v, "?"), "colorR": f"colored R {v} s", "lever": f"lever arm {v} m",
            "offset": f"offset {v} m", "transpose": "transposed alignment", "yaw90": "heading error 90°"}[f]


# Okabe-Ito colour + marker per error family (markers differ, so the families stay distinguishable in grayscale)
STY = {"delay": ("#009E73", "o"), "biasdrift": ("#E69F00", "s"), "gap": ("#56B4E9", "^"), "qscale": ("#D55E00", "D"),
       "rscale": ("#CC79A7", "v"), "lever": ("#0072B2", "h"), "offset": ("#0072B2", "h"), "colorR": ("#7F7F7F", "P"),
       "transpose": ("#000000", "<"), "yaw90": ("#000000", ">")}
HOLLOW = {"offset"}
FAMNAME = {"delay": "delay", "biasdrift": "bias drift", "gap": "IMU gap", "qscale": "Q ratio", "rscale": "R ratio",
           "lever": "lever arm", "offset": "offset", "colorR": "colored R", "transpose": "transposed alignment",
           "yaw90": "heading error 90°"}

_mt.SHRINK_FACTOR = 0.9
FONT = "Liberation Sans"
import matplotlib.font_manager as _fm
if FONT not in {f.name for f in _fm.fontManager.ttflist}:
    FONT = "DejaVu Sans"          # fallback when Liberation Sans is not installed; the figures then differ slightly in text width
plt.rcParams.update({"font.family": FONT, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic",
                     "mathtext.bf": FONT + ":bold", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "axes.titlesize": 8.5, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 3, "ytick.major.size": 3,
                     "hatch.linewidth": 0.6})
W_FULL = 174 / 25.4
MIN_PT = 7.0

D = json.loads(RES2.read_text())
X = json.loads(RESX.read_text())
ALL = list(D["d"]["cal"].keys())
MAIN38 = [c for c in ALL if c not in ("delay:0.001", "biasdrift_late:6", "biasdrift_late:16")]
assert len(MAIN38) == 38

# Rows of the v11 Table 4 (nine levels of the main comparison + four measurement-side comparison levels)
MAIN9 = ["delay:0.3", "delay:0.5", "biasdrift:3", "biasdrift:6", "biasdrift:16", "gap:2", "gap:4", "qscale:0.3", "qscale:0.1"]
CTRL4 = ["offset:16", "lever:16", "rscale:1.5", "rscale:4"]
T4 = MAIN9 + CTRL4


def save(fig, name):
    for ext, kw in (("png", {"dpi": 300}), ("pdf", {})):
        fig.savefig(OUT / f"{name}.{ext}", **kw)
    plt.close(fig)
    print("wrote", name)


def finish(fig, name):
    fig.canvas.draw()
    bad = [(t.get_text()[:30], t.get_fontsize()) for t in fig.findobj(matplotlib.text.Text)
           if t.get_text().strip() and t.get_visible() and t.get_fontsize() < MIN_PT - 1e-6]
    if bad:
        print("  WARNING small text in", name, bad[:5])
    save(fig, name)


def dval(c):
    x = D["d"]["cal"][c]
    return x["d_D1"], x["ci_D1"][0], x["ci_D1"][1]


def dcov(c, T):
    x = D["dcov"]["cal"][c][str(T)]
    return x["mean"], x["ci"][0], x["ci"][1]


def sym(ax, lin, linscale):
    ax.set_xscale("symlog", linthresh=lin, linscale=linscale, base=10)


def mk_kw(fam, ms=4.2, mew=0.9):
    col, mk = STY[fam]
    return dict(marker=mk, ms=ms, mfc="white" if fam in HOLLOW else col, mec=col, mew=mew)


# ======================================================================================================================
# Fig. 1  design
# ======================================================================================================================
BLUE, ORANGE, GREEN, GREY = "#0072B2", "#D55E00", "#009E73", "#666666"


def box(ax, x, y, w, h, text, fc="#F2F2F2", ec="#444444", bold=False, fs=8, lw=0.9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.9", fc=fc, ec=ec, lw=lw))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal",
            linespacing=1.25)


def arrow(ax, x0, y0, x1, y1, color="#333333"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, shrinkA=0, shrinkB=0))


def fig1_design():
    fig, ax = plt.subplots(figsize=(W_FULL, 5.1))
    ax.set_xlim(0, 100); ax.set_ylim(0, 80); ax.axis("off")
    # a: world and two runs
    ax.text(0, 78.5, "a  One world, two runs", fontsize=9, fontweight="bold", va="center")
    ax.add_patch(Rectangle((0, 60.2), 55, 14, fc="none", ec=BLUE, lw=0.8, ls=(0, (3, 2))))
    box(ax, 1.5, 64, 15, 8, "trajectory", fc="#E8F1F8", ec=BLUE)
    box(ax, 20, 64, 15, 8, "noise day\n(sensor noise)", fc="#E8F1F8", ec=BLUE)
    box(ax, 38.5, 64, 15, 8, "random seed", fc="#E8F1F8", ec=BLUE)
    ax.text(18, 68, "+", ha="center", va="center", fontsize=10); ax.text(36.5, 68, "+", ha="center", va="center", fontsize=10)
    ax.text(27.5, 61.7, "= one world", ha="center", va="center", color=BLUE, fontweight="bold")
    box(ax, 66, 65.5, 33, 8, "Fault world: with the error\n(one error, one level)", fc="#FBE9DD", ec=ORANGE)
    box(ax, 66, 55.5, 33, 8, "Twin: same world,\nwithout the error", fc="#E4F4EE", ec=GREEN)
    arrow(ax, 55, 69, 66, 69.5); arrow(ax, 55, 65, 66, 61)
    # b: outage fork and coverage
    ax.text(0, 52, "b  Outage test: how often does the 95% region contain the true position?", fontsize=9, fontweight="bold", va="center")
    y0, h = 39, 5
    ax.add_patch(Rectangle((1, y0), 33, h, fc=GREEN, ec="none", alpha=0.85))
    ax.text(17.5, y0 + h / 2, "GNSS updates normal", ha="center", va="center", color="white", fontweight="bold")
    ax.add_patch(Rectangle((34, y0), 40, h, fc="white", ec=ORANGE, hatch="////", lw=1.0))
    ax.text(54, y0 + h / 2, "no GNSS for 60 s", ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.2))
    ax.plot([34, 34], [y0 - 1.5, y0 + h + 2], color="black", lw=1.2)
    ax.text(34, y0 + h + 4.2, "outage start: state copied", ha="center", va="center")
    for T, xx in ((10, 34 + 40 * 10 / 60), (30, 34 + 40 * 30 / 60)):
        ax.plot([xx, xx], [y0 - 1.5, y0], color=BLUE, lw=1.4)
        ax.text(xx, y0 - 3.5, f"T = {T} s", ha="center", va="center", color=BLUE, fontweight="bold")
    ax.annotate("", xy=(74, y0 - 7), xytext=(34, y0 - 7), arrowprops=dict(arrowstyle="->", color=GREY, lw=0.8))
    ax.text(54, y0 - 8.6, "time since outage start", ha="center", va="center", color=GREY)
    box(ax, 78, y0 - 4, 21, 14, "inside the 95%\nregion at T?\n(NEES $\\leq$ 5.991)\n$\\rightarrow$ coverage at T", fc="#E8F1F8", ec=BLUE)
    arrow(ax, 74, y0 + 2.5, 78, y0 + 2.5)
    box(ax, 1, 21.2, 42, 6.4, "coverage change = coverage (fault world)\n$-$ coverage (twin)", fc="#F2F2F2")
    box(ax, 53, 21.2, 30, 6.4, "harmful at T if the change\nis $-$0.10 or worse", fc="#FBE9DD", ec=ORANGE, bold=True)
    arrow(ax, 43, 24.4, 53, 24.4)
    # c: innovation checks
    ax.text(0, 16.6, "c  Innovation checks, on the same run while GNSS is available", fontsize=9, fontweight="bold", va="center")
    for y, nm, mid in ((7.8, "position innovation\n(position NIS, run mean)", "shift d: paired change in NIS\n$\\div$ SD of fault-free runs"),
                       (0.6, "velocity innovation\n(velocity NIS, run mean)", "run-average velocity NIS")):
        box(ax, 1, y, 28, 6.0, nm, fc="#E8F1F8", ec=BLUE)
        box(ax, 36, y, 31, 6.0, mid, fc="#F2F2F2")
        box(ax, 74, y, 25, 6.0, "flagged share: fixed\nthreshold, fault-free runs", fc="#FBE9DD", ec=ORANGE)
        arrow(ax, 29, y + 3, 36, y + 3); arrow(ax, 67, y + 3, 74, y + 3)
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)
    finish(fig, "v14_fig1_design")



# ======================================================================================================================
# excess flagged share (fault world minus twin, paired resampling) from the post-hoc file
# ======================================================================================================================
DET_KEY = {"mean": "a", "cusum": "c1", "window": "c3_60", "velocity": "du"}


def excess(kind, c):
    """(excess flagged share, ci_lo, ci_hi) of check `kind` at level c; the window (init / bias) is the one stored in the row"""
    r = X["detectors"][DET_KEY[kind]]["rows"][c]
    return r["diff"], r["diff_ci"][0], r["diff_ci"][1]


# ======================================================================================================================
# Fig. 2  harm against excess flagged share (a) and against NIS shift (b), shared vertical axis
# ======================================================================================================================
LAB2A = {  # level: (label x, label y, ha) in data coordinates.  Levels at x = 0 form a left column, ordered top to bottom
    # by their y value, one label per ~0.06 of y; the leader lines go to the points.  Right-hand labels sit beside their points.
    "offset:16": (-0.14, 0.075, "right"), "delay:0.3": (-0.14, 0.0, "right"), "delay:0.5": (-0.14, -0.17, "right"),
    "biasdrift:3": (-0.14, -0.235, "right"), "gap:2": (-0.14, -0.30, "right"), "gap:4": (-0.14, -0.46, "right"),
    "biasdrift:6": (-0.14, -0.58, "right"), "biasdrift:16": (-0.14, -0.86, "right"),
    "qscale:0.3": (0.30, -0.66, "left"), "qscale:0.1": (0.40, -0.87, "left"), "lever:16": (0.80, 0.11, "right"),
    "rscale:1.5": (0.70, -0.22, "right"), "rscale:4": (0.76, -0.44, "right"),
}

def label_pts(ax, lab, xy):
    for c, (tx, ty, ha) in lab.items():
        x, y = xy(c)
        ax.annotate(level_label(c), (x, y), xytext=(tx, ty), textcoords="data", ha=ha, va="center", fontsize=7.5, color="#222222",
                    zorder=4, arrowprops=dict(arrowstyle="-", lw=0.4, color="#888888", shrinkA=1.5, shrinkB=3,
                                              relpos={"right": (1, 0.5), "left": (0, 0.5)}[ha]))


def fig2_harm_vs_flag():
    fig = plt.figure(figsize=(W_FULL, 4.5))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.3, 1], left=0.075, right=0.99, top=0.915, bottom=0.265, wspace=0.05)
    axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1], sharey=axA)
    YL = (-1.03, 0.17)
    for ax in (axA, axB):
        ax.set_ylim(*YL)
        ax.axhline(HARM, color="#444444", lw=0.8, ls=(0, (4, 2)), zorder=1)
    # ---- a
    axA.set_xlim(-0.55, 1.03)
    axA.axvline(0, color="#444444", lw=1.0, zorder=1)
    axA.set_xticks([0, 0.25, 0.5, 0.75, 1]); axA.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    for c in MAIN38:
        m, lo, hi = excess("mean", c)
        y = dcov(c, 30)[0]
        fam = c.split(":")[0]
        lab = c in LAB2A
        axA.plot([lo, hi], [y, y], color="#555555" if lab else "#C4C4C4", lw=1.0 if lab else 0.6, solid_capstyle="butt", zorder=2)
        axA.plot([m], [y], ls="none", zorder=3, alpha=1.0 if lab else 0.5, **mk_kw(fam, ms=5.0 if lab else 3.4, mew=0.9 if lab else 0.7))
    label_pts(axA, LAB2A, lambda c: (excess("mean", c)[0], dcov(c, 30)[0]))
    axA.set_xlabel("excess flagged share of the position check\n(fault world − twin; 95% interval)")
    axA.set_ylabel("coverage change at T = 30 s")
    axA.set_title("a  flagged more often than its twin?", loc="left", fontweight="bold")
    axA.text(0.012, YL[0] + 0.012, "same as twin", fontsize=7.5, color="#444444", ha="left", va="bottom")
    axA.text(-0.54, HARM + 0.008, "harm bound −0.10", fontsize=7.5, color="#444444", ha="left", va="bottom")
    # ---- b
    sym(axB, 0.1, 0.7)
    axB.set_xlim(-3.5, 45)
    axB.add_patch(Rectangle((-SMALL, -1.2), 2 * SMALL, 1.2 + HARM, fc="#E3E3E3", ec="none", zorder=0))
    for s in (-SMALL, SMALL):
        axB.axvline(s, color="#888888", lw=0.7, ls=(0, (1, 2)), zorder=1)
    axB.axvline(0, color="#BBBBBB", lw=0.5, zorder=0)
    for c in MAIN38:
        x, y = dval(c)[0], dcov(c, 30)[0]
        lab = c in LAB2A
        axB.plot([x], [y], ls="none", zorder=3, **mk_kw(c.split(":")[0], ms=5.0 if lab else 3.4, mew=0.9 if lab else 0.7))
    axB.set_xticks([-3, -1, -0.2, 0, 0.2, 1, 10, 30])
    axB.set_xticklabels(["−3", "−1", "−0.2", "0", "0.2", "1", "10", "30"])
    axB.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axB.set_xlabel("shift of the mean position NIS, in run-to-run SDs\n(symmetric log axis)")
    axB.set_title("b  how far the run-average NIS moves", loc="left", fontweight="bold")
    axB.text(-0.01, YL[0] + 0.012, "harmful, shift\nwithin ±0.2", ha="center", va="bottom", fontsize=7.5, color="#333333", fontweight="bold", linespacing=1.15)
    axB.tick_params(labelleft=False)
    for ax in (axA, axB):
        ax.spines["left"].set_visible(ax is axA)
    axB.tick_params(left=False)
    fams = ["delay", "biasdrift", "gap", "qscale", "rscale", "lever", "offset", "colorR", "transpose", "yaw90"]
    H = [Line2D([], [], ls="none", label=FAMNAME[f], **mk_kw(f, ms=4.5)) for f in fams]
    H += [Line2D([], [], ls="none", marker="o", ms=5.0, mfc="#777777", mec="#777777", label="large markers: labeled levels"),
          Line2D([], [], ls="none", marker="o", ms=3.0, mfc="#777777", mec="#777777", label="small markers: other levels")]
    fig.legend(handles=H, loc="lower center", ncol=4, frameon=False, columnspacing=1.2, handletextpad=0.3, fontsize=7.5,
               labelspacing=0.3, bbox_to_anchor=(0.5, 0.0))
    finish(fig, "v14_fig2_harm_vs_flag")


# ======================================================================================================================
# Fig. 3  excess flagged share by level, four checks: three position checks (left) and the velocity check (right)
# ======================================================================================================================
def rowlayout(groups):
    ypos, y, ylab, yt, seps = {}, 0.0, [], [], []
    for lv in groups:
        for c in lv:
            ypos[c] = y; yt.append(y); ylab.append(level_label(c)); y += 1
        seps.append(y - 0.5); y += 0.35
    return ypos, yt, ylab, seps[:-1], y - 0.35


def fig3_excess_by_check():
    groups = [MAIN9[:2], MAIN9[2:5], MAIN9[5:7], MAIN9[7:], ["offset:16"], ["lever:16"], ["rscale:1.5", "rscale:4"]]
    ypos, yt, ylab, seps, ymax = rowlayout(groups)
    fig = plt.figure(figsize=(W_FULL, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], left=0.155, right=0.99, top=0.92, bottom=0.2, wspace=0.06)
    axP = fig.add_subplot(gs[0]); axV = fig.add_subplot(gs[1], sharey=axP)
    PA = {"mean": ("run mean", "#0072B2", "o", -0.24), "cusum": ("CUSUM", "#E69F00", "s", 0.0),
          "window": ("window maximum (N = 60)", "#000000", "^", 0.24)}
    for ax, kinds in ((axP, PA), (axV, {"velocity": ("velocity run mean", "#D55E00", "D", 0.0)})):
        ax.axvline(0, color="#444444", lw=1.0, zorder=1)
        for s in seps:
            ax.axhline(s, color="#DDDDDD", lw=0.5, zorder=0)
        for kind, (lab, col, mk, off) in kinds.items():
            for c, yy in ypos.items():
                m, lo, hi = excess(kind, c)
                ax.plot([lo, hi], [yy + off, yy + off], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
                ax.plot([m], [yy + off], ls="none", marker=mk, ms=4.2, mfc=col, mec=col, zorder=3)
        ax.set_xlim(-0.12, 1.03)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax.set_xlabel("excess flagged share (fault world − twin; 95% interval)")
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    axP.set_ylim(ymax + 0.5, -0.8)
    axP.set_yticks(yt); axP.set_yticklabels(ylab)
    axV.tick_params(labelleft=False)
    axP.set_title("a  three checks on the position innovation", loc="left", fontweight="bold")
    axV.set_title("b  check on the velocity innovation", loc="left", fontweight="bold")
    H = [Line2D([], [], color=col, marker=mk, ms=4.2, lw=1.0, label=lab) for lab, col, mk, off in PA.values()]
    H.append(Line2D([], [], color="#D55E00", marker="D", ms=4.2, lw=1.0, label="velocity run mean"))
    fig.legend(handles=H, loc="lower center", ncol=4, frameon=False, columnspacing=1.6, handletextpad=0.5,
               bbox_to_anchor=(0.57, 0.0))
    finish(fig, "v14_fig3_excess_by_check")


# ======================================================================================================================
# Fig. 4  position-level errors against outage length
# ======================================================================================================================
def fig4_position_level():
    fig, axs = plt.subplots(1, 2, figsize=(W_FULL, 3.1), sharey=True, constrained_layout=True)
    for ax, fam, ttl in zip(axs, ("lever", "offset"), ("lever arm error", "constant position offset (NIS shift exactly zero)")):
        col, _ = STY[fam]
        lv = [c for c in MAIN38 if c.startswith(fam + ":")]
        xs = [float(c.split(":")[1]) for c in lv]
        ax.axhspan(-1.0, HARM, color="#EDEDED", lw=0, zorder=0)
        for T, ls in ((10, "-"), (30, (0, (1, 1.6)))):
            m = np.array([dcov(c, T)[0] for c in lv]); lo = np.array([dcov(c, T)[1] for c in lv]); hi = np.array([dcov(c, T)[2] for c in lv])
            ax.fill_between(xs, lo, hi, color=col, alpha=0.16, lw=0)
            ax.plot(xs, m, ls=ls, color=col, lw=1.2, **mk_kw(fam, ms=4.4))
        ax.axhline(HARM, color="#444444", lw=0.8, ls=(0, (4, 2)))
        ax.text(xs[2], 0.075, "outage length T = 30 s (dotted)", ha="center", va="center", fontsize=7.5, color=col)
        ax.text(5.5, -0.58, "T = 10 s (solid)", ha="right", va="center", fontsize=7.5, color=col)
        ax.set_xscale("log")
        ax.set_xticks(xs); ax.set_xticklabels([f"{x:g}" for x in xs]); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("size of the error (m)")
        ax.set_title(ttl, loc="left", fontweight="bold")
        ax.set_ylim(-0.97, 0.12)
    axs[0].set_ylabel("coverage change (fault world − twin)")
    axs[0].text(0.52, HARM - 0.02, "harm bound", fontsize=7.5, va="top", color="#444444")
    axs[0].text(0.52, -0.9, "shaded: change of −0.10 or worse", fontsize=7.5, va="bottom", color="#444444")
    finish(fig, "v14_fig4_position_level")






# ======================================================================================================================
# Supplement figure: paired position check (offline) and four R settings
# ======================================================================================================================
def figS_r_settings_paired():
    groups = [MAIN9[:2], MAIN9[2:5], MAIN9[5:7], MAIN9[7:], ["offset:16"], ["lever:16"], ["rscale:1.5", "rscale:4"]]
    ypos, yt, ylab, seps, ymax = rowlayout(groups)
    five = ["delay:0.5", "biasdrift:16", "gap:4", "qscale:0.3", "qscale:0.1"]
    fig = plt.figure(figsize=(W_FULL, 6.3))
    gs = fig.add_gridspec(2, 2, height_ratios=[len(T4) + 2.3, 5.2 + 2.4], width_ratios=[1.45, 1], left=0.15, right=0.99, top=0.93,
                          bottom=0.085, wspace=0.07, hspace=0.42)
    axB = fig.add_subplot(gs[0, 0]); axC = fig.add_subplot(gs[1, 0]); axL = fig.add_subplot(gs[:, 1]); axL.axis("off")
    fasb = []
    for c, yy in ypos.items():
        p, fa = D["det"]["b"][c]["power"], D["det"]["b"][c]["fa"]
        axB.plot([p], [yy], ls="none", marker="D", ms=4.0, mfc="white", mec="#7A3E9D", mew=1.0, zorder=3)
        fasb.append(fa)
    mid = (min(fasb) + max(fasb)) / 2
    axB.axvspan(min(min(fasb), mid - 0.004), max(max(fasb), mid + 0.004), color="#BBBBBB", alpha=0.55, lw=0, zorder=0)
    for s in seps:
        axB.axhline(s, color="#DDDDDD", lw=0.5, zorder=0)
    axB.set_ylim(ymax + 0.5, -0.8); axB.set_yticks(yt); axB.set_yticklabels(ylab)
    axB.set_title("a  paired position check, offline (needs the twin)", loc="left", fontweight="bold")
    SET = [("calibrated R (baseline)", "cal", "#0072B2", "p", -0.27), ("enlarged R (variance × 4)", "cons", "#E69F00", "h", -0.09),
           ("retuned R (mean NIS = 2)", "rstar", "#009E73", "v", 0.09), ("reduced R (× 0.55)", "rfix", "#CC79A7", "*", 0.27)]
    fac = []
    for k, c in enumerate(five):
        for lab, key, col, mk, off in SET:
            if key == "cal":
                p, fa = D["det"]["a"][c]["power"], D["det"]["a"][c]["fa"]
            else:
                x = D["det_set"][key][c]; p, fa = x["a"], x["fa_a"]
            fac.append(fa)
            axC.plot([p], [k + off], ls="none", marker=mk, ms=6.2 if mk == "*" else 4.8, mfc="white", mec=col, mew=1.2, zorder=3)
    axC.axvspan(min(fac), max(fac), color="#BBBBBB", alpha=0.55, lw=0, zorder=0)
    axC.set_ylim(len(five) - 0.5, -0.6); axC.set_yticks(range(len(five))); axC.set_yticklabels([level_label(c) for c in five])
    for k in range(len(five) - 1):
        axC.axhline(k + 0.5, color="#DDDDDD", lw=0.5, zorder=0)
    axC.set_title("b  position run-mean check under four R settings", loc="left", fontweight="bold")
    for ax in (axB, axC):
        ax.set_xlim(-0.03, 1.03); ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax.set_xlabel("flagged share (fault world)")
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    HA = [Line2D([], [], ls="none", marker="D", ms=4.0, mfc="white", mec="#7A3E9D", mew=1.0, label="paired position check (a)"),
          Rectangle((0, 0), 1, 1, fc="#BBBBBB", alpha=0.55, ec="none", label="false-alarm rate of the check")]
    legA = axL.legend(handles=HA, loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False, fontsize=7.5, title="panel a",
                      title_fontsize=7.5, alignment="left", handletextpad=0.5, labelspacing=0.3, borderaxespad=0)
    axL.add_artist(legA)
    HC = [Line2D([], [], ls="none", marker=mk, ms=6.2 if mk == "*" else 4.8, mfc="white", mec=col, mew=1.2, label=lab) for lab, key, col, mk, off in SET]
    axL.legend(handles=HC, loc="upper left", bbox_to_anchor=(0.0, 0.5), frameon=False, fontsize=7.5, title="panel b",
               title_fontsize=7.5, alignment="left", handletextpad=0.5, labelspacing=0.3, borderaxespad=0)
    finish(fig, "v14_figS_r_settings_paired")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fig1_design()
    fig2_harm_vs_flag()
    fig3_excess_by_check()
    fig4_position_level()
    figS_r_settings_paired()


if __name__ == "__main__":
    main()
