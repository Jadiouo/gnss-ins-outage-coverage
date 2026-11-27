"""Figures and generated tables for paper A (C2 synthetic fault injection).
Reads aggregate markdown reports only (no per-epoch / per-fork data).
Run:  systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 .venv/bin/python -I figures/make_figs_A.py
Input : runs/c2_formal_20261025/report_auto.md  (sections 3, 5b, 6)
        runs/c2_velnis_20261031/tables/power_all.csv  (post hoc velocity-innovation NIS, detector nisv_mean, column paired_up; v3)
Output: figures/paper_A/fig1_*.pdf, fig2_*_v9.pdf, fig3_*.pdf (+ .png previews) and figures/paper_A/gen_tables.md
        (set FIG_OUT=<scratch dir> to write everything elsewhere; 2026-11-19 v9 run: FIG_OUT=<scratch dir>, then only
        fig2_position_level_severity_v9.{pdf,png} copied to figures/paper_A)
v3: the visibility axis is explicitly the position-innovation NIS; a triangle marks levels that the post hoc one-sided velocity NIS
sees at power >= 0.4 (it does not move a level between quadrants).
"""
import os
import re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
# 2026-11-19: FIG_OUT lets a run write into a scratch folder, so that only the changed figure
# (fig2_position_level_severity_v9) is copied into figures/paper_A and the older files stay untouched.
OUT = Path(os.environ.get("FIG_OUT", ROOT / "figures" / "paper_A"))
OUT.mkdir(parents=True, exist_ok=True)
SRC = ROOT / "runs/c2_formal_20261025/report_auto.md"
VELCSV = ROOT / "runs/c2_velnis_20261031/tables/power_all.csv"
FLOAT = re.compile(r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?")
C = {"position": "#0072B2", "delay": "#009E73", "qscale": "#D55E00", "rscale": "#CC79A7",
     "biasdrift": "#E69F00", "gap": "#56B4E9", "binary": "#666666"}
# 2026-11-27 journal-size pass (GPS Solutions: 174 mm or 84 mm wide, lettering 7 to 10 pt at FINAL size).
# Every figure is drawn at its final size (no bbox_inches="tight"), in Liberation Sans (Arial-metric), so 1 pt in the file = 1 pt on the page.
import matplotlib._mathtext as _mt
_mt.SHRINK_FACTOR = 0.9          # mathtext sub/superscripts (the T in Delta_T): 0.9 x 8 pt = 7.2 pt instead of 5.6 pt
FONT = "Liberation Sans"
STYLE = {"font.family": FONT, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic",
         "mathtext.bf": FONT + ":bold", "font.size": 8, "pdf.fonttype": 42}
plt.rcParams.update(STYLE)
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
W_FULL, W_COL = 174 / 25.4, 84 / 25.4   # 6.850 in, 3.307 in
TEXT = SRC.read_text().splitlines()


def section_rows(heading_prefix, header_prefix):
    """Rows of the first table (header starting with header_prefix) inside the section whose heading starts with heading_prefix."""
    start = next(i for i, l in enumerate(TEXT) if l.startswith(heading_prefix))
    for i in range(start + 1, len(TEXT)):
        if TEXT[i].startswith("## ") and i > start:
            break
        if TEXT[i].startswith(header_prefix):
            out = []
            for l in TEXT[i + 2:]:
                if not l.startswith("|"):
                    break
                out.append([c.strip() for c in l.strip().strip("|").split("|")])
            return out
    raise RuntimeError(heading_prefix)


def f1(s):
    m = FLOAT.search(s)
    return float(m.group()) if m else float("nan")


def ci(s):
    m = re.search(r"\[([-+]?\d*\.?\d+),\s*([-+]?\d*\.?\d+)\]", s)
    return (float(m.group(1)), float(m.group(2))) if m else (float("nan"), float("nan"))


def power(s):
    return 0.0 if s.startswith("0 (") else f1(s)


cells = {}
for r in section_rows("## 3. R = calibrated", "| cell | class | d10"):
    fam, lvl = r[0].split(":")
    cells[r[0]] = dict(name=r[0], fam=fam, lvl=float(lvl), d10=f1(r[2]), d30=f1(r[3]), d60=f1(r[4]),
                       d10ci=ci(r[2]), d30ci=ci(r[3]), dnis=f1(r[5]), pw=power(r[7]), pw_dn=power(r[9]),
                       unh=f1(r[13]))
assert len(cells) == 38
CL = list(cells.values())
import csv as _csv0
with open(VELCSV, newline="") as _f0:
    _vr = {r["cell"]: r for r in _csv0.DictReader(_f0) if r["detector"] == "nisv_mean"}
for c in CL:   # post hoc velocity-innovation NIS, one-sided up, paired power
    c["vel1"] = float(_vr[c["name"]]["paired_up"])
assert all("vel1" in c for c in CL) and len(_vr) == 38


def group(c):
    fam = c["fam"]
    if fam in ("lever", "offset", "colorR"):
        return "position"
    if fam in ("transpose", "yaw90"):
        return "binary"
    return fam


# ------------------------------------------------------------------ Fig 1 (labels de-overlapped)
def spread(ys, gap):
    """Minimum-spacing label y positions (simple 1-D repel, keeps order)."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    pos = [ys[i] for i in order]
    for _ in range(200):
        moved = False
        for k in range(1, len(pos)):
            if pos[k] - pos[k - 1] < gap:
                d = (gap - (pos[k] - pos[k - 1])) / 2
                pos[k - 1] -= d; pos[k] += d; moved = True
        if not moved:
            break
    res = [0] * len(ys)
    for k, i in enumerate(order):
        res[i] = pos[k]
    return res


def human(n):
    """Readable label for a cell id (Fig. 2 point labels)."""
    f, v = n.split(":")
    return {"lever": f"lever arm {v} m", "rscale": f"R x{v}", "qscale": f"Q x{v}", "biasdrift": f"bias drift k={v}",
            "gap": f"IMU gap {v} s", "delay": f"delay {v} s", "yaw90": "heading 90\u00b0"}[f]


fig, axs = plt.subplots(1, 2, figsize=(W_FULL, 4.3), sharey=True)
LAB = ["lever:16", "rscale:4", "qscale:0.1", "qscale:0.3", "biasdrift:16", "biasdrift:6", "biasdrift:3",
       "gap:4", "gap:2", "delay:0.5", "yaw90:1"]
for ax, key, T in zip(axs, ("d10", "d30"), (10, 30)):
    ax.fill_between([-0.04, 0.4], -1.07, -0.10, color="#f2dede", zorder=0, lw=0)   # power < 0.4 and Delta <= -0.10
    ax.axhline(-0.10, color="k", lw=0.8, ls="--")
    ax.axvline(0.4, color="k", lw=0.8, ls=":")
    for c in CL:
        g = group(c)
        ax.scatter(c["pw"], c[key], s=16, marker="s" if g == "delay" else "o",
                   facecolors="none" if c["fam"] == "offset" else C[g], edgecolors=C[g], linewidths=0.9,
                   alpha=0.85, zorder=3)
    pts = [cells[n] for n in LAB]
    right = [c for c in pts if c["pw"] < 0.5]
    left = [c for c in pts if c["pw"] >= 0.5]
    for grp, x0, ha in ((right, 0.148, "left"), (left, 0.90, "right")):
        ys = spread([c[key] for c in grp], 0.08)
        for c, y in zip(grp, ys):
            ax.annotate(human(c["name"]), (c["pw"], c[key]), xytext=(x0, y), fontsize=7.5, ha=ha, va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.4, color="#888888", shrinkA=0, shrinkB=2))
    ax.set_xlim(-0.04, 1.08)
    ax.set_xlabel("paired position-NIS power (5% false alarm)")
    ax.set_title(f"T = {T} s", fontsize=8)
axs[0].set_ylabel(r"coverage change $\Delta_T$ (fault $-$ same-world baseline)")
axs[0].set_ylim(-1.07, 0.18)
axs[0].text(0.42, -1.05, "shaded: harmful and invisible\n(power < 0.4, $\\Delta_T \\leq -0.10$)", fontsize=8, color="#a94442", va="bottom")
H = [plt.Line2D([], [], marker="o", ls="", color=C[k], label=l) for k, l in
     (("position", "lever arm / colored R"), ("delay", "delay"), ("qscale", "Q scale"), ("rscale", "R scale"),
      ("biasdrift", "bias drift"), ("gap", "IMU gap"), ("binary", "binary faults"))]
H.append(plt.Line2D([], [], marker="o", ls="", mfc="none", color=C["position"], label="offset (hollow; invisible by construction)"))
fig.legend(handles=H, loc="lower center", ncol=4, fontsize=8, frameon=False, columnspacing=1.2, handletextpad=0.3, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.13, 1, 1))
fig.savefig(OUT / "fig1_coverage_vs_nis_power.pdf")      # final size, no bbox_inches="tight"
fig.savefig(OUT / "fig1_coverage_vs_nis_power.png", dpi=300)
plt.close(fig)

# ------------------------------------------------------------------ Fig 2 (unchanged design)
fig, ax = plt.subplots(figsize=(W_COL, 3.1))
for fam, mk, col in (("lever", "o", C["position"]), ("offset", "s", "#999999")):
    cs = sorted([c for c in CL if c["fam"] == fam], key=lambda c: c["lvl"])
    x = [c["lvl"] for c in cs]
    for key, ls, lab in (("d10", "-", "T=10 s"), ("d30", ":", "T=30 s")):
        ax.plot(x, [c[key] for c in cs], ls=ls, marker=mk, ms=3.5, color=col,
                label=("lever arm" if fam == "lever" else fam) + f", {lab}")   # v9: plain name, not the family id "lever"
        ax.fill_between(x, [c[key + "ci"][0] for c in cs], [c[key + "ci"][1] for c in cs], color=col, alpha=0.12, lw=0)
ax.axhline(-0.10, color="k", lw=0.8, ls="--")
ax.axvspan(0.45, 3.0, color="#dddddd", alpha=0.5, zorder=0)
ax.set_ylim(-0.97, 0.19)     # headroom above the curves for the note (layout only)
ax.text(0.5, 0.045, "lever arm <=3 m\n(inference, not measured)", fontsize=7.5, va="bottom")
ax.set_xscale("log")
ax.set_xticks([0.5, 1, 2, 4, 8, 16]); ax.set_xticklabels(["0.5", "1", "2", "4", "8*", "16*"])
ax.set_xlabel("severity (m); * added after the pilot")
ax.set_ylabel(r"$\Delta_T$")
ax.legend(fontsize=7.5, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.10), handlelength=1.8)
fig.tight_layout()
fig.savefig(OUT / "fig2_position_level_severity_v9.pdf")   # v9: new name (legend wording); old file kept
fig.savefig(OUT / "fig2_position_level_severity_v9.png", dpi=600)
plt.close(fig)

# ------------------------------------------------------------------ Fig 3: two-dimensional classification map
VIS, HARM = 0.4, -0.10   # presentation convention (not preregistered)
NAMES = [("lever", "lever"), ("offset", "offset†"), ("colorR", "colored-R"), ("delay", "delay"),
         ("biasdrift", "bias drift"), ("gap", "IMU gap"), ("transpose", "transpose"), ("yaw90", "heading 90°")]
UNIT = {"lever": " m", "offset": " m", "colorR": " s", "delay": " s", "biasdrift": "k", "gap": " s"}


def fam_label(c):
    f, v = c["fam"], c["lvl"]
    if f == "qscale":
        return ("Q too small", 1 if v < 1 else 0) if v < 1 else ("Q too large", 1)
    if f == "rscale":
        return ("R too small", 1) if v > 1 else ("R too large", 1)
    return (dict(NAMES)[f], 1)


def fmt(v):
    return f"{v:g}"


quad = {T: {(vis, harm): {} for vis in (True, False) for harm in (True, False)} for T in (10, 30)}
for c in CL:
    name, _ = fam_label(c)
    for T, key in ((10, "d10"), (30, "d30")):
        q = (c["pw"] >= VIS, c[key] <= HARM)
        quad[T][q].setdefault(name, []).append(c)


# boundary cells from scripts/taxonomy_sensitivity.py (run it first): a (cell, T) whose quadrant is not the same in all 18 settings
import csv as _csv
_SENS = ROOT / "runs/taxonomy_sens_20261031/stability.csv"
BOUND = set()
if _SENS.exists():
    with open(_SENS, newline="") as _f:
        BOUND = {(r["cell"], int(r["T"])) for r in _csv.DictReader(_f) if r["status"] == "boundary"}
else:
    print("WARNING: stability.csv not found; Fig. 3 drawn without boundary marks")


def describe(name, cs, T=None):
    cs = sorted(cs, key=lambda c: c["lvl"])
    f = cs[0]["fam"]
    mark = lambda c: ("\u2021" if (c["name"], T) in BOUND else "") + ("\u25b2" if c["vel1"] >= VIS else "")
    if f in ("transpose", "yaw90"):
        return name + mark(cs[0])
    fm = lambda c: fmt(c["lvl"]) + mark(c)
    lv = ", ".join(fm(c) for c in cs)
    if f in ("qscale", "rscale"):
        lv = ", ".join("x" + fm(c) for c in cs)
    elif f == "biasdrift":
        lv = "k=" + ", ".join(fm(c) for c in cs)
    elif f == "colorR":
        lv = "τ=" + ", ".join(fm(c) for c in cs) + " s"
    else:
        lv += UNIT.get(f, "")
    return f"{name} ({lv})"


fig, axs = plt.subplots(1, 2, figsize=(7.6, 5.2))
for ax, T in zip(axs, (10, 30)):
    ax.set_xlim(0, 2); ax.set_ylim(0, 2); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True)
    ax.axvline(1, color="k", lw=0.8); ax.axhline(1, color="k", lw=0.8)
    box = {(True, True): (1, 1), (False, True): (0, 1), (True, False): (1, 0), (False, False): (0, 0)}
    shade = {(False, True): "#f2dede"}
    for (vis, harm), (x0, y0) in box.items():
        if (vis, harm) in shade:
            ax.add_patch(plt.Rectangle((x0, y0), 1, 1, color=shade[(vis, harm)], zorder=0))
        items = quad[T][(vis, harm)]
        y = y0 + 0.93
        for name in sorted(items):
            txt = describe(name, items[name], T)
            # wrap
            words, line, lines = txt.split(" "), "", []
            for w in words:
                if len(line) + len(w) + 1 > 30:
                    lines.append(line); line = w
                else:
                    line = (line + " " + w).strip()
            lines.append(line)
            ax.text(x0 + 0.04, y, "\n".join(lines), fontsize=7.2, va="top", ha="left")
            y -= 0.075 * len(lines) + 0.018
    ax.set_title(f"T = {T} s", fontsize=8)
    ax.text(0.5, -0.03, "invisible to position NIS\n(power < 0.4)", ha="center", va="top", fontsize=6.8, transform=ax.transData)
    ax.text(1.5, -0.03, "detected by position NIS\n(power ≥ 0.4)", ha="center", va="top", fontsize=6.8, transform=ax.transData)
    ax.text(-0.03, 1.5, "harmful\n(Δ ≤ −0.10)", ha="right", va="center", fontsize=6.8, rotation=90)
    ax.text(-0.03, 0.5, "not harmful\n(Δ > −0.10)", ha="right", va="center", fontsize=6.8, rotation=90)
fig.text(0.5, 0.005, "† offset: invisible to every innovation by construction. ‡ boundary: quadrant differs in some of the 18 cut-off settings (App. G). "
         "▲ one-sided velocity-innovation NIS sees this level at power ≥ 0.4 (post hoc, Sec. 6; does not move the level).\n"
         "Axis = paired two-sided position-innovation NIS power. Cut-offs are a post hoc presentation convention.", ha="center", fontsize=6)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(OUT / "fig3_taxonomy_map.pdf", bbox_inches="tight")
fig.savefig(OUT / "fig3_taxonomy_map.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ------------------------------------------------------------------ generated tables (copied programmatically from report_auto)
def s3(x):
    return f"{x:+.3f}"


md = []
md.append("### GEN-A: full catalogue, 38 levels (R calibrated, gate on)\n")
md.append("| cell | NIS power | dNIS | d10 [95% CI] | d30 [95% CI] | d60 | unhealed |\n|---|---|---|---|---|---|---|")
for c in CL:
    md.append(f"| {c['name']} | {c['pw']:.2f} | {c['dnis']:+.3f} | {s3(c['d10'])} [{c['d10ci'][0]:+.2f}, {c['d10ci'][1]:+.2f}] "
              f"| {s3(c['d30'])} [{c['d30ci'][0]:+.2f}, {c['d30ci'][1]:+.2f}] | {s3(c['d60'])} | {c['unh']:.2f} |")
# main table
ROWS = [("Lever arm (m)", "lever", [2, 4, 8, 16]), ("Constant offset (m)", "offset", [2, 4, 16]),
        ("Colored R, tau (s)", "colorR", [5, 120]), ("GNSS-IMU delay (s)", "delay", [0.3, 0.5]),
        ("Bias drift (k)", "biasdrift", [3, 6, 16]), ("Q too small (x)", "qscale", [0.3, 0.1]),
        ("IMU gap (s)", "gap", [2, 4]), ("Axis transpose", "transpose", [1]), ("Heading 90", "yaw90", [1]),
        ("Q too large (x)", "qscale", [3, 10]), ("R too small (R scale >1)", "rscale", [1.5, 2.5, 4]),
        ("R too large (R scale <1)", "rscale", [0.5])]
md.append("\n### GEN-B: Table 1 rows\n")
md.append("| mechanism | pos. NIS power | d10 | d30 | vel. NIS 1-sided (post hoc) |\n|---|---|---|---|---|")
for lab, fam, lv in ROWS:
    cs = [next(c for c in CL if c["fam"] == fam and abs(c["lvl"] - v) < 1e-9) for v in lv]
    md.append(f"| {lab} [{' / '.join(fmt(v) for v in lv)}] | {' / '.join(f'{c['pw']:.2f}' for c in cs)} | "
              f"{' / '.join(s3(c['d10']) for c in cs)} | {' / '.join(s3(c['d30']) for c in cs)} | {' / '.join(f'{c['vel1']:.2f}' for c in cs)} |")
# gate comparison
ng = section_rows("## 5b.", "| cell | class | d10")
md.append("\n### GEN-C: innovation gate on vs off, coverage change\n")
md.append("| cell | d10 on | d10 off | d30 on | d30 off | d60 on | d60 off |\n|---|---|---|---|---|---|---|")
for r in ng:
    c = cells[r[0]]
    md.append(f"| {r[0]} | {s3(c['d10'])} | {s3(f1(r[2]))} | {s3(c['d30'])} | {s3(f1(r[3]))} | {s3(c['d60'])} | {s3(f1(r[4]))} |")
# F1
f1rows = section_rows("## 6. Pre-registered", "| class (top) | T |")
md.append("\n### GEN-D: F1 (Holm m=20)\n")
md.append("| hypothesis | T | mean d | se | Holm p | reject |\n|---|---|---|---|---|---|")
for r in f1rows:
    md.append(f"| {r[0].split(' (')[0]} | {r[1]} | {r[2]} | {r[3]} | {r[6]} | {r[7]} |")
md.append("\n### Fig 3 membership (for checking)\n")
for T in (10, 30):
    for (vis, harm), items in quad[T].items():
        md.append(f"- T={T} vis={vis} harm={harm}: " + "; ".join(describe(n, cs, T) for n, cs in sorted(items.items())))
(OUT / "gen_tables.md").write_text("\n".join(md) + "\n")
print("done", OUT)
