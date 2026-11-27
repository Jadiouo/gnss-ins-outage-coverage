#!/usr/bin/env python
"""Cut-off sensitivity of the Section 6 classification (post hoc; reads existing outputs, estimates nothing new).

Every (cell, T) is assigned to one of four quadrants (harmful/not x NIS-visible/not) under a grid of
  harm cut-offs  {-0.05, -0.10, -0.15}   (harmful  <=> delta <= cut)
  vis  cut-offs  {0.2, 0.4, 0.6}         (visible  <=> paired NIS power >= cut)
  thresholds     {pooled, within-donor}  (which power column is used)
= 18 settings.  A (cell, T) is "stable" if all 18 settings give the same quadrant, else "boundary".

Reads : runs/c2_formal_20261025/report_auto.md   section 3  (delta10, delta30, via scripts/taxonomy_table.parse_cal_table)
        runs/c2_detectors_20261031/tables/power_all.csv   rows detector == nis_mean, columns pooled_two / donor_two
Writes: runs/taxonomy_sens_20261031/{grid_long.csv, stability.csv, stability.md}
Run   : .venv/bin/python -I scripts/taxonomy_sensitivity.py
"""
import csv
import itertools
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

HARM_CUTS = (-0.05, -0.10, -0.15)
VIS_CUTS = (0.2, 0.4, 0.6)
THRESHOLDS = ("pooled", "donor")
EPS = 1e-9
OUT = ROOT / "runs/taxonomy_sens_20261031"


def classify(delta, power, harm_cut, vis_cut):
    """Quadrant label.  harmful <=> delta <= harm_cut ; visible <=> power >= vis_cut (both with a tiny tolerance for float ties)."""
    harmful = delta <= harm_cut + EPS
    visible = power >= vis_cut - EPS
    return ("harmful" if harmful else "not harmful") + " & " + ("visible" if visible else "invisible")


def settings():
    return list(itertools.product(HARM_CUTS, VIS_CUTS, THRESHOLDS))


def stability(delta, power_pooled, power_donor):
    """-> (assignments {setting: quadrant}, modal quadrant, n_modal, n_total, 'stable' | 'boundary')."""
    pw = {"pooled": power_pooled, "donor": power_donor}
    asg = {s: classify(delta, pw[s[2]], s[0], s[1]) for s in settings()}
    cnt = Counter(asg.values())
    modal, n_modal = cnt.most_common(1)[0]
    return asg, modal, n_modal, len(asg), ("stable" if n_modal == len(asg) else "boundary")


def build(c2, power):
    """c2: {cell: {d10, d30, ...}} ; power: {cell: (pooled, donor)}  ->  list of per-(cell, T) result dicts."""
    rows = []
    for cell, r in c2.items():
        for T, key in ((10, "d10"), (30, "d30")):
            asg, modal, n_modal, n_tot, status = stability(r[key], *power[cell])
            rows.append({"cell": cell, "T": T, "delta": r[key], "power_pooled": power[cell][0], "power_donor": power[cell][1],
                         "modal": modal, "n_modal": n_modal, "n_total": n_tot, "status": status, "asg": asg})
    return rows


def load():
    import taxonomy_table as tt
    c2 = tt.parse_cal_table(tt.C2_REPORT.read_text())
    power = {}
    with open(ROOT / "runs/c2_detectors_20261031/tables/power_all.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["detector"] == "nis_mean":
                power[r["cell"]] = (float(r["pooled_two"]), float(r["donor_two"]))
    missing = set(c2) - set(power)
    if missing:
        raise ValueError(f"no power row for {sorted(missing)}")
    return c2, power


def write(rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "grid_long.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "T", "delta", "power_pooled", "power_donor", "harm_cut", "vis_cut", "threshold", "quadrant"])
        for r in rows:
            for (h, v, th), q in r["asg"].items():
                w.writerow([r["cell"], r["T"], r["delta"], r["power_pooled"], r["power_donor"], h, v, th, q])
    with open(OUT / "stability.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "T", "delta", "power_pooled", "power_donor", "modal_quadrant", "n_same", "n_total", "status"])
        for r in rows:
            w.writerow([r["cell"], r["T"], r["delta"], r["power_pooled"], r["power_donor"], r["modal"], r["n_modal"], r["n_total"], r["status"]])
    lines = ["# Cut-off sensitivity of the Section 6 classification (post hoc)", "",
             "Settings: harm cut-off in {-0.05, -0.10, -0.15} x visibility cut-off in {0.2, 0.4, 0.6} x threshold in {pooled, within-donor} = 18. "
             "'n same' = settings that give the modal quadrant; 'stable' = 18/18, else 'boundary'.", "",
             "| cell | T | delta | power pooled | power donor | modal quadrant | n same /18 | status |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['cell']} | {r['T']} | {r['delta']:+.3f} | {r['power_pooled']:.2f} | {r['power_donor']:.2f} | {r['modal']} | {r['n_modal']} | {r['status']} |")
    n = Counter((r["T"], r["status"]) for r in rows)
    lines += ["", f"Counts: T=10 stable {n[(10, 'stable')]}, boundary {n[(10, 'boundary')]}; T=30 stable {n[(30, 'stable')]}, boundary {n[(30, 'boundary')]}."]
    (OUT / "stability.md").write_text("\n".join(lines) + "\n")


def main():
    c2, power = load()
    rows = build(c2, power)
    write(rows)
    n = Counter((r["T"], r["status"]) for r in rows)
    print(f"{len(rows)} (cell,T) rows; stable/boundary: T10 {n[(10,'stable')]}/{n[(10,'boundary')]}, T30 {n[(30,'stable')]}/{n[(30,'boundary')]}; wrote {OUT}")


if __name__ == "__main__":
    main()
