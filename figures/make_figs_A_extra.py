"""Extra figures for paper A: fig0_design (method schematic) and fig4_velocity_channel (post hoc velocity NIS).
Run: systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 .venv/bin/python -I figures/make_figs_A_extra.py
Input: runs/c2_velnis_20261031/tables/power_all.csv (position: nis_mean, paired_two; velocity: nisv_mean, paired_up; as Table 2).
Output: figures/paper_A/fig0_design_v9.{pdf,png} (2026-11-19: in-figure wording aligned with draft v9; old fig0_design.* kept),
        fig4_velocity_channel.{pdf,png}
v9 figure only: .venv/bin/python -I figures/make_figs_A_extra.py fig0
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "paper_A"
CSV = ROOT / "runs/c2_velnis_20261031/tables/power_all.csv"
BLUE, ORANGE, GREEN, RED, GREY, SKY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#666666", "#56B4E9"
# 2026-11-27 journal-size pass (GPS Solutions: 174 mm or 84 mm wide, lettering 7 to 10 pt at FINAL size).
# Every figure is drawn at its final size (no bbox_inches="tight"), in Liberation Sans (Arial-metric), so 1 pt in the file = 1 pt on the page.
import matplotlib._mathtext as _mt
_mt.SHRINK_FACTOR = 0.9          # mathtext sub/superscripts (the T in Delta_T): 0.9 x 8 pt = 7.2 pt instead of 5.6 pt
FONT = "Liberation Sans"
STYLE = {"font.family": FONT, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic",
         "mathtext.bf": FONT + ":bold", "font.size": 8, "pdf.fonttype": 42}
plt.rcParams.update(STYLE)
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
W_FULL = 174 / 25.4              # 6.850 in


def box(ax, x, y, w, h, text, fc="#F2F2F2", ec="#444444", fs=8, bold=False, ha="center"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.0",
                                fc=fc, ec=ec, lw=0.9))
    tx = x + w / 2 if ha == "center" else x + 1.2
    ax.text(tx, y + h / 2, text, ha=ha, va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", linespacing=1.25)


def arrow(ax, x0, y0, x1, y1, color="#333333"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, shrinkA=0, shrinkB=0))


def fig0():
    fig, ax = plt.subplots(figsize=(W_FULL, 4.8))
    ax.set_xlim(0, 100); ax.set_ylim(0, 66); ax.axis("off")
    # --- row 1: timeline
    ax.text(0, 64.3, "a. Outage test on one trajectory (one world = drive x seed)", fontsize=9, fontweight="bold", va="center")
    y0, h = 50, 5
    ax.add_patch(Rectangle((1, y0), 33, h, fc=GREEN, ec="none", alpha=0.85))
    ax.text(17.5, y0 + h / 2, "GNSS updates normal", ha="center", va="center", color="white", fontweight="bold")
    ax.add_patch(Rectangle((34, y0), 40, h, fc="white", ec=ORANGE, hatch="////", lw=1.0))
    ax.text(54, y0 + h / 2, "no GNSS for 60 s (outage)", ha="center", va="center",
            bbox=dict(fc="white", ec="none", pad=1.2))
    ax.plot([34, 34], [y0 - 1.5, y0 + h + 3], color="black", lw=1.2)
    ax.text(34, y0 + h + 4.8, "outage start (every 60 s):\nstate copied", ha="center", va="center", fontsize=8)  # v9: was "fork"
    for T, xx in ((10, 34 + 40 * 10 / 60), (30, 34 + 40 * 30 / 60)):
        ax.plot([xx, xx], [y0 - 1.5, y0], color=BLUE, lw=1.4)
        ax.text(xx, y0 - 3.3, f"T = {T} s", ha="center", va="center", color=BLUE, fontweight="bold")
    ax.annotate("", xy=(74, y0 - 7), xytext=(34, y0 - 7), arrowprops=dict(arrowstyle="->", color=GREY, lw=0.8))
    ax.text(54, y0 - 8.6, "time since outage start", ha="center", va="center", color=GREY, fontsize=8)
    box(ax, 78, 45, 21, 13, "At T = 10 s and 30 s:\nNEES$_T$ $\\leq$ 5.991 ?\n(inside 95% region)\n$\\rightarrow$ coverage $c_T$", fc="#E8F1F8", ec=BLUE, fs=8)
    arrow(ax, 74, 52.5, 78, 52.5)
    # --- row 2: pairing
    ax.text(0, 36.5, "b. Paired coverage change (same world, same noise)", fontsize=9, fontweight="bold", va="center")
    box(ax, 1, 25.5, 25, 7, "Fault run\n(1 of 38 levels, 10 families)", fc="#FBE9DD", ec=ORANGE, fs=8)
    box(ax, 1, 16, 25, 7, "Baseline run\n(same world, no fault)", fc="#E4F4EE", ec=GREEN, fs=8)
    box(ax, 33, 19.5, 27, 9, "$\\Delta_T = c_T$(fault) $-$ $c_T$(baseline)\naveraged over 6 seeds,\nthen 17 drives", fs=8)
    arrow(ax, 26, 29, 33, 25.5); arrow(ax, 26, 19.5, 33, 22.5)
    box(ax, 71, 19.5, 28, 9, "Harmful at T if\n$\\Delta_T \\leq -0.10$", fc="#FBE9DD", ec=ORANGE, bold=True)
    arrow(ax, 60, 24, 71, 24)
    # --- row 3: detector + 2x2
    ax.text(0, 10.5, "c. Detector (offline, paired)", fontsize=9, fontweight="bold", va="center")
    box(ax, 1, 1, 28, 7.5, "Position-innovation NIS,\nfault run vs its baseline", fc="#E8F1F8", ec=BLUE, fs=8)
    box(ax, 35, 1, 26, 7.5, "Detected by position NIS?\n(power vs 5% false alarm)", fs=8)
    arrow(ax, 29, 4.75, 35, 4.75)
    # 2x2
    gx, gy, cw, chh = 71, 1, 14, 6.8
    labels = [("harmful,\ninvisible", "#F6D3E4"), ("harmful,\ndetected", "#FBE9DD"),
              ("not harmful,\ninvisible", "#F2F2F2"), ("not harmful,\ndetected", "#E4F4EE")]
    for i, (t, c) in enumerate(labels):
        cx = gx + (i % 2) * cw; cy = gy + (1 - i // 2) * chh
        ax.add_patch(Rectangle((cx, cy), cw, chh, fc=c, ec="#444444", lw=0.8))
        ax.text(cx + cw / 2, cy + chh / 2, t, ha="center", va="center", fontsize=8)
    arrow(ax, 61, 4.75, 70.5, 4.75)
    arrow(ax, 85, 19.5, 85, 15.0, color=ORANGE)  # from harmful box toward grid
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig0_design_v9.{ext}", dpi=300)   # no bbox_inches: file is exactly W_FULL wide   # v9: new name, fig0_design.* (old wording) kept for older drafts
    plt.close(fig)


def load():
    d = {}
    for r in csv.DictReader(open(CSV)):
        d[(r["cell"], r["detector"])] = r
    return d


def fig4():
    d = load()
    cells = sorted({k[0] for k in d})
    fams = [("delay", "Delay (s)"), ("gap", "IMU gap (s)"), ("biasdrift", "Bias drift (k)"),
            ("qscale", "Q scale (x)"), ("rscale", "R scale (x)"), ("colorR", "Colored R (s)"),
            ("lever", "Lever arm (m)"), ("offset", "Constant offset (m)")]
    fig, axes = plt.subplots(3, 3, figsize=(W_FULL, 5.9), sharey=True)
    axes = axes.ravel()
    for ax, (f, title) in zip(axes, fams):
        lv = sorted((c for c in cells if c.split(":")[0] == f), key=lambda c: float(c.split(":")[1]))
        xs = range(len(lv))
        pos = [float(d[(c, "nis_mean")]["paired_two"]) for c in lv]
        vel = [float(d[(c, "nisv_mean")]["paired_up"]) for c in lv]
        ax.axhline(0.05, color="#888888", ls="--", lw=0.8)
        ax.plot(xs, pos, "o-", color=BLUE, ms=4, lw=1.3, label="Position NIS (two-sided)")
        ax.plot(xs, vel, "s-", color=ORANGE, ms=4, lw=1.3, label="Velocity NIS (one-sided, post hoc)")
        ax.set_xticks(list(xs)); ax.set_xticklabels([c.split(":")[1] for c in lv])
        ax.set_title(title, fontsize=8, loc="left")
        ax.set_ylim(-0.04, 1.04)
        if f == "offset":
            ax.text(0.5, 0.5, "0 for every level\n(invisible to every\ninnovation by construction)", transform=ax.transAxes,   # line breaks only; same words
                    ha="center", va="center", fontsize=8, color=GREY)
    # binary panel
    ax = axes[8]
    bl = [("transpose:1", "transposed\nalignment"), ("yaw90:1", "heading\n90\u00b0")]   # 2026-11-27: degree sign as a plain character (mathtext ^\circ came from a fallback math font and extracted as a different character)
    xs = [0, 1]
    ax.axhline(0.05, color="#888888", ls="--", lw=0.8)
    ax.plot(xs, [float(d[(c, "nis_mean")]["paired_two"]) for c, _ in bl], "o", color=BLUE, ms=5)
    ax.plot(xs, [float(d[(c, "nisv_mean")]["paired_up"]) for c, _ in bl], "s", color=ORANGE, ms=5)
    ax.set_xticks(xs); ax.set_xticklabels([t for _, t in bl]); ax.set_xlim(-0.5, 1.5)
    ax.set_title("Binary faults", fontsize=8, loc="left")
    for i in (0, 3, 6):
        axes[i].set_ylabel("Detection power")
    for ax in axes[6:]:
        ax.set_xlabel("Severity level")
    axes[8].set_xlabel("")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h + [plt.Line2D([], [], color="#888888", ls="--", lw=0.8)], l + ["0.05 (false-alarm level)"],
               loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig4_velocity_channel.{ext}", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- Fig. 4: taxonomy heat map (family x severity, two T panels)
GRID = ROOT / "runs/taxonomy_sens_20261031/grid_long.csv"
QUADS = ["harmful & invisible", "harmful & visible", "not harmful & invisible", "not harmful & visible"]
QCOL = {"harmful & invisible": "#D55E00", "harmful & visible": "#E69F00",
        "not harmful & invisible": "#BDBDBD", "not harmful & visible": "#56B4E9"}   # Okabe-Ito based
MAIN = dict(harm_cut=-0.10, vis_cut=0.4, threshold="pooled")


def fig3_heatmap():
    rows = list(csv.DictReader(open(GRID)))
    for r in rows:
        r["T"] = int(r["T"]); r["harm_cut"] = float(r["harm_cut"]); r["vis_cut"] = float(r["vis_cut"])
    main = {(r["cell"], r["T"]): r["quadrant"] for r in rows
            if (r["harm_cut"], r["vis_cut"], r["threshold"]) == (MAIN["harm_cut"], MAIN["vis_cut"], MAIN["threshold"])}
    nsame = {}
    for r in rows:
        k = (r["cell"], r["T"])
        nsame[k] = nsame.get(k, 0) + (r["quadrant"] == main[k])
    assert all(len([1 for r in rows if (r["cell"], r["T"]) == k]) == 18 for k in main)
    vel = {r["cell"]: float(r["paired_up"]) for r in csv.DictReader(open(CSV)) if r["detector"] == "nisv_mean"}
    levels = {}
    for c, _T in main:
        f, v = c.split(":"); levels.setdefault(f, set()).add(float(v))
    g = lambda f, pred=lambda v: True, rev=False: [f"{f}:{v:g}" for v in sorted(levels[f], reverse=rev) if pred(v)]
    FAM = [("GNSS\u2013IMU delay", g("delay"), lambda v: f"{v:g} s"),
           ("IMU gap", g("gap"), lambda v: f"{v:g} s"),
           ("bias drift", g("biasdrift"), lambda v: f"k={v:g}"),
           ("Q too small", g("qscale", lambda v: v < 1, True), lambda v: f"x{v:g}"),
           ("Q too large", g("qscale", lambda v: v > 1), lambda v: f"x{v:g}"),
           ("R too small", g("rscale", lambda v: v > 1), lambda v: f"x{v:g}"),
           ("R too large", g("rscale", lambda v: v < 1, True), lambda v: f"x{v:g}"),
           ("colored R", g("colorR"), lambda v: f"{v:g} s"),
           ("lever arm", g("lever"), lambda v: f"{v:g} m"),
           ("constant offset\n(invisible by\nconstruction)", g("offset"), lambda v: f"{v:g} m"),
           ("binary faults", ["transpose:1", "yaw90:1"], None)]
    BIN = {"transpose:1": "trans-\nposed", "yaw90:1": "heading\n90\u00b0"}
    assert sum(len(f[1]) for f in FAM) == 38
    X0, GAP, NC = 1.05, 0.2, 6                         # inches
    CH = 0.47
    CW = (W_FULL - 0.05 - X0 - GAP) / (2 * NC)        # cell width so that the figure is exactly W_FULL wide
    W = W_FULL - 0.1
    Hh = len(FAM) * CH
    HT = Hh + 1.3 + 0.6
    fig = plt.figure(figsize=(W_FULL, HT))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W + 0.1); ax.set_ylim(HT - 0.6, -0.6); ax.axis("off")
    cnt = {T: {q: 0 for q in QUADS} for T in (10, 30)}
    for ti, T in enumerate((10, 30)):
        xo = X0 + ti * (NC * CW + GAP)
        ax.text(xo + NC * CW / 2, -0.38, f"T = {T} s", ha="center", va="center", fontsize=9, fontweight="bold")
        ax.text(xo, -0.08, "milder \u2192 more severe", ha="left", va="center", fontsize=8, color="#444444")
        for ri, (fname, cells, lab) in enumerate(FAM):
            if ti == 0:
                ax.text(X0 - 0.08, ri * CH + CH / 2, fname, ha="right", va="center", fontsize=8,
                        linespacing=1.05)
            for ci, c in enumerate(cells):
                q, n = main[(c, T)], nsame[(c, T)]
                cnt[T][q] += 1
                alpha = 1.0 if n == 18 else 0.25 + 0.5 * n / 18
                hatch = "////" if c.startswith("offset") else None
                x, y = xo + ci * CW, ri * CH
                ax.add_patch(Rectangle((x + 0.015, y + 0.015), CW - 0.03, CH - 0.03, fc=QCOL[q], alpha=alpha,
                                       ec="none", lw=0))
                if hatch:
                    ax.add_patch(Rectangle((x + 0.015, y + 0.015), CW - 0.03, CH - 0.03, fc="none", ec="#ffffff",
                                           hatch=hatch, lw=0, alpha=0.55))
                top = BIN[c] if lab is None else lab(float(c.split(":")[1]))
                if lab is None:
                    ax.text(x + CW / 2, y + 0.15, top, ha="center", va="center", fontsize=8, linespacing=0.95)
                    ax.text(x + CW / 2, y + 0.37, f"{n}/18", ha="center", va="center", fontsize=8)
                else:
                    ax.text(x + CW / 2, y + 0.14, top, ha="center", va="center", fontsize=8)
                    ax.text(x + CW / 2, y + 0.35, f"{n}/18", ha="center", va="center", fontsize=8,
                            fontweight="bold" if n == 18 else "normal")
                if vel[c] >= 0.4:
                    ax.plot([x + CW - 0.06], [y + 0.06], marker="^", ms=3.8, mfc="k", mec="white", mew=0.5, ls="")
    # legend
    ly = Hh + 0.22
    QLAB = {"harmful & invisible": "harmful, invisible to position NIS", "harmful & visible": "harmful, detected",
            "not harmful & invisible": "not harmful, invisible", "not harmful & visible": "not harmful, detected"}
    items = [(QCOL[q], QLAB[q]) for q in QUADS]
    for xx, (col, lab) in zip((0.1, 2.3, 3.6, 5.2), items):
        ax.add_patch(Rectangle((xx, ly), 0.22, 0.17, fc=col, ec="none"))
        ax.text(xx + 0.28, ly + 0.085, lab, fontsize=8, va="center")
    ly2 = ly + 0.36
    ax.add_patch(Rectangle((0.1, ly2), 0.22, 0.17, fc=QCOL["harmful & invisible"], ec="none", alpha=1))
    ax.add_patch(Rectangle((0.34, ly2), 0.22, 0.17, fc=QCOL["harmful & invisible"], ec="none", alpha=0.5))
    ax.text(0.62, ly2 + 0.085, "n/18: of 18 cut-off settings, how many give this class; paler = unstable (n < 18)", fontsize=8, va="center")  # v9 wording (was quadrant/boundary)
    ly3 = ly2 + 0.34
    ax.plot([0.21], [ly3 + 0.085], marker="^", ms=4.8, mfc="k", mec="white", mew=0.5, ls="")
    ax.text(0.34, ly3 + 0.085, "post hoc velocity NIS \u2265 0.4 (does not change the color)", fontsize=8, va="center")  # v9 (was "not in quadrant")
    ax.add_patch(Rectangle((4.2, ly3), 0.22, 0.17, fc="#D55E00", ec="none"))
    ax.add_patch(Rectangle((4.2, ly3), 0.22, 0.17, fc="none", ec="#ffffff", hatch="////", lw=0, alpha=0.55))
    ax.text(4.48, ly3 + 0.085, "invisible by construction", fontsize=8, va="center")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig3_taxonomy_heatmap.{ext}", dpi=300)
    plt.close(fig)
    # cross-check against csv rows of the main setting
    for T in (10, 30):
        csvc = {q: sum(1 for r in rows if r["T"] == T and r["quadrant"] == q and
                       (r["harm_cut"], r["vis_cut"], r["threshold"]) == (-0.10, 0.4, "pooled")) for q in QUADS}
        print(f"T={T}: drawn {cnt[T]}  csv {csvc}  match={cnt[T] == csvc}  total={sum(cnt[T].values())}")
        assert cnt[T] == csvc
    nb = sum(1 for k in main if nsame[k] < 18)
    print("boundary (n<18):", nb, "of", len(main), "; stable:", len(main) - nb)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    import sys
    if "heatmap" in sys.argv:
        fig3_heatmap()
    elif "fig4" in sys.argv:          # 2026-11-27: Fig. 5 only (fig4_velocity_channel); the no-argument run would also rewrite the older fig3_taxonomy_heatmap.*
        fig4()
    elif "fig0" in sys.argv:          # v9: redraw only Fig. 1 (fig0_design_v9); Fig. 4 heat map is made by make_fig4_v9.py
        fig0()
    else:
        fig0(); fig4(); fig3_heatmap()
