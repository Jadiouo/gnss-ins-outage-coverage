"""Tests for scripts/taxonomy_sensitivity.py on a small artificial table (no project data)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import taxonomy_sensitivity as S


def test_classify_quadrants_and_ties():
    assert S.classify(-0.30, 0.0, -0.10, 0.4) == "harmful & invisible"
    assert S.classify(-0.30, 0.9, -0.10, 0.4) == "harmful & visible"
    assert S.classify(0.05, 0.0, -0.10, 0.4) == "not harmful & invisible"
    assert S.classify(0.05, 0.9, -0.10, 0.4) == "not harmful & visible"
    assert S.classify(-0.100, 0.0, -0.10, 0.4) == "harmful & invisible"      # exactly on the cut counts as harmful
    assert S.classify(-0.099, 0.4, -0.10, 0.4) == "not harmful & visible"    # exactly on the cut counts as visible


def test_settings_count():
    assert len(S.settings()) == 18


def test_stable_cell_far_from_all_cuts():
    asg, modal, n, tot, status = S.stability(-0.60, 0.0, 0.0)
    assert (modal, n, tot, status) == ("harmful & invisible", 18, 18, "stable")


def test_boundary_cell_on_harm_cut():
    # delta -0.100 is harmful for cuts -0.05 and -0.10 but not for -0.15 -> 12 of 18 harmful
    asg, modal, n, tot, status = S.stability(-0.100, 0.0, 0.0)
    assert status == "boundary" and modal == "harmful & invisible" and n == 12


def test_boundary_cell_donor_threshold_changes_visibility():
    # pooled power 0.0, donor power 0.45: visible under donor at vis cuts 0.2 and 0.4 (2 harm-cuts-independent) -> 6 of 18 visible
    asg, modal, n, tot, status = S.stability(-0.60, 0.0, 0.45)
    assert status == "boundary" and modal == "harmful & invisible" and n == 12
    assert sum(q == "harmful & visible" for q in asg.values()) == 6


def test_build_on_artificial_table():
    c2 = {"a:1": {"d10": -0.5, "d30": 0.05}, "b:1": {"d10": -0.10, "d30": -0.10}}
    power = {"a:1": (1.0, 1.0), "b:1": (0.0, 0.0)}
    rows = {(r["cell"], r["T"]): r for r in S.build(c2, power)}
    assert rows[("a:1", 10)]["status"] == "stable" and rows[("a:1", 10)]["modal"] == "harmful & visible"
    assert rows[("a:1", 30)]["status"] == "stable" and rows[("a:1", 30)]["modal"] == "not harmful & visible"
    assert rows[("b:1", 10)]["status"] == "boundary"
