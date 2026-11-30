"""Tests of the per-run summary table and of the tools that read it (new in the release layout; the frozen tests are not changed).

The per-run summaries (data/exp2_run_summaries.csv.gz) are NOT in the public repository (available from the author on request; see data/README.md), so the tests that need the table
are skipped when it is absent.  The tests of the shipped result files and of the tools run either way."""
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pytest

from coast import r2_analysis as R
from coast import summaries as S

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "data" / "exp2_run_summaries.csv.gz"
needs_table = pytest.mark.skipif(not TABLE.exists(), reason="the per-run summaries are not in the public repository (available from the author on request)")


@pytest.fixture(scope="module")
def runs():
    if not TABLE.exists():
        pytest.skip("the per-run summaries are not in the public repository")
    return S.read_runs(TABLE)


@needs_table
def test_table_has_every_world_and_cell(runs):
    assert len(runs) == 13464
    assert len({(r["drive"], r["seed"]) for r in runs}) == 646
    assert sorted({r["drive"] for r in runs}) == [f"T{i:02d}" for i in range(1, 18)]
    assert sorted({r["donor"] for r in runs}) == [str(i) for i in range(1, 9)]
    idx = R.RunIndex(runs)
    assert idx.nD == 17 and idx.nG == 8 and len(idx.A3) == 646
    fault = [r for r in runs if r["seed"] in R.FAULT_SEEDS]
    assert len(fault) == 102 * 100


@needs_table
def test_table_contains_no_dates_names_or_paths():
    text = gzip.open(TABLE, "rt").read()
    # a date (2020-05-14 or 20200514) that is not part of a longer number
    assert not re.search(r"(?<![0-9.eE+-])20[12]\d-?[01]\d-?[0-3]\d(?![0-9])", text)
    assert not re.search(r"US-(MTV|SF|LAX|SJC|RWC)|/home/|@", text)


@needs_table
def test_roundtrip_of_a_run(runs):
    r = next(x for x in runs if x["label"] == "biasdrift:16" and x["setting"] == "cal")
    row = S.flatten(r, {w: {"pos": r["bank"][w]["pos"], "vel": r["bank"][w]["vel"], "n": r["bank"][w]["n"]} for w in S.WINDOWS})
    assert row["cov.30"] == r["cov"][30] and row["x.bias.nis"] == r["x"]["bias"]["nis"]
    assert row["det.bias.c1|0.02|pos"] == r["det"]["bias"]["c1|0.02|pos"]


@needs_table
def test_coverage_and_nis_in_plausible_ranges(runs):
    ok = [r for r in runs if not r["failed"]]
    for r in ok:
        for T, v in r["cov"].items():
            assert np.isnan(v) or 0.0 <= v <= 1.0
        assert r["x"]["init"]["nis"] > 0


def test_shipped_tables_match_the_result_files():
    import importlib.util
    spec = importlib.util.spec_from_file_location("make_tables", ROOT / "scripts" / "make_tables.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    rd = ROOT / "results" / "exp2"
    Rr = json.load(open(rd / "result_r2.json")); X = json.load(open(rd / "posthoc_20261128/excess_flags.json"))
    t4 = m.table4(Rr, X).splitlines()
    assert len(t4) == 2 + 13
    # bias drift k = 16: coverage change at 30 s is -0.863 and the position excess flagged share is -0.039 (Table 4 of the article)
    row = next(l for l in t4 if l.startswith("| Bias drift k = 16"))
    assert "−0.863" in row and "−0.039 [−0.088, +0.020]" in row


def test_compare_json_detects_a_difference():
    import importlib.util
    spec = importlib.util.spec_from_file_location("compare_json", ROOT / "scripts" / "compare_json.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    a = {"x": {"a": 1.0, "b": [1.0, float("nan")]}}
    assert m.compare(a, {"x": {"a": 1.0, "b": [1.0, float("nan")]}})["x"]["bad"] == 0
    assert m.compare(a, {"x": {"a": 1.1, "b": [1.0, float("nan")]}})["x"]["bad"] == 1


def test_released_posthoc_json_has_nothing_split_by_noise_day():
    """With the public rule donor = dates[(crc32(trajectory) + seed) mod n], world counts or flags per noise day identify the recording dates of the noise pool; they must not be shipped."""
    d = json.load(open(ROOT / "results" / "exp2" / "posthoc_20261130" / "posthoc_v14.json"))["A"]
    assert "composition_days" not in d and "days_by_seed" not in d
    for W in d["by_window"].values():
        for k in ("weights", "twin_vs_calval_by_day", "twin_flags_by_day"):
            assert k not in W
        assert all(k not in g for g in W["table"].values() for k in ("n", "flagged", "rate"))
        assert "day" not in W["without_top_day"]


def test_no_per_run_or_per_world_file_is_tracked():
    import subprocess
    out = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True)
    if out.returncode != 0:
        pytest.skip("not a git checkout")
    bad = [f for f in out.stdout.split() if f.startswith("data/") and f != "data/README.md"]
    assert not bad, bad
