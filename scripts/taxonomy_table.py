#!/usr/bin/env python
"""Parser of the main C2 result table (Section 3 of the C2 report), used by the classification scripts.

Reads : runs/c2_formal_20261025/report_auto.md   section 3 (R = calibrated): d10/d30/d60, paired NIS power (two-sided),
        along-track power, dNIS, unhealed
Used by: scripts/taxonomy_sensitivity.py and scripts/taxonomy_sens_unrounded.py (parse_cal_table, C2_REPORT)

Public snapshot: the original file also built a table that combined these numbers with outputs of another, unpublished
study.  That part and its inputs are not included here; the two functions below are unchanged.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
C2_REPORT = ROOT / "runs/c2_formal_20261025/report_auto.md"


def _num(s):
    """First float in a markdown cell; '0 (...)' -> 0.0; '-' / '' -> None."""
    m = re.search(r"[-+]?\d+(?:\.\d+)?", s)
    return float(m.group()) if m else None


def parse_cal_table(text):
    """Section 3 of report_auto.md ('R = calibrated (main condition)') -> {cell: {col: float|str}}."""
    m = re.search(r"^## 3\. R = calibrated.*?(?=^## 4\.)", text, re.S | re.M)
    if not m:
        raise ValueError("section 3 not found in C2 report")
    lines = [ln for ln in m.group().splitlines() if ln.startswith("|")]
    header = [c.strip() for c in lines[0].strip("|").split("|")]
    out = {}
    for ln in lines[2:]:
        cells = [c.strip() for c in ln.strip("|").split("|")]
        if len(cells) != len(header):
            continue
        row = dict(zip(header, cells))
        out[row["cell"]] = {
            "class": row["class"],
            "d10": _num(row["d10"]), "d30": _num(row["d30"]), "d60": _num(row["d60"]),
            "dnis": _num(row["dNIS"]), "nis_power": _num(row["PAIRED NIS two"]),
            "along_power": _num(row["PAIRED along two"]), "unhealed": _num(row["unhealed"]),
        }
    return out
