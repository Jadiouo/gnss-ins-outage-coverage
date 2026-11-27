#!/usr/bin/env python
"""C5 stage-1 analysis -> report.md (+ result.json).  Mechanical: every verdict and the stage-2 GO/NO-GO come from src/coast/c5_analysis.py, nothing is read by hand.
  python -I scripts/c5_analyze.py --formal F/results.jsonl --baseline B/results.jsonl --c2 runs/c2_formal_20261025/merged/results_formal.jsonl runs/c2_formal_20261025/merged/results_base.jsonl \
        --regress R/regress.json --out report.md --json result.json"""
import argparse, json, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from coast import c2_analysis as an, c5_analysis as C


def _json(o):
    if isinstance(o, dict):
        return {(f"{k[0]}@T{k[1]}" if isinstance(k, tuple) else str(k)): _json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_json(x) for x in o]
    if isinstance(o, (np.floating, np.integer, np.bool_)):
        return o.item()
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--formal", nargs="+", required=True); ap.add_argument("--baseline", nargs="+", required=True); ap.add_argument("--c2", nargs="+", required=True, help="frozen C2 results (A's baseline and cells)")
    ap.add_argument("--regress", nargs="*", default=[]); ap.add_argument("--out", required=True); ap.add_argument("--json")
    a = ap.parse_args()
    reg = [json.load(open(p)) for p in a.regress]
    res = C.analyze(an.read_jsonl(a.formal), an.read_jsonl(a.baseline), an.read_jsonl(a.c2), reg)
    txt = C.render(res); Path(a.out).write_text(txt); print(txt)
    if a.json:
        Path(a.json).write_text(json.dumps(_json(res), indent=1) + "\n")


if __name__ == "__main__":
    main()
