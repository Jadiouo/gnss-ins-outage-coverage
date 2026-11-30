"""Compare two JSON result files leaf by leaf.

    python -I scripts/compare_json.py recomputed.json shipped.json [--keys det,d,dcov] [--tol 0]

Prints, per top-level key, the number of numeric leaves compared, the largest absolute difference, the number of leaves that differ, and the keys that are
present in only one file.  Strings and booleans must be equal.  NaN equals NaN.  Exit code 0 when every compared leaf is within the tolerance."""
import argparse
import json
import math
import sys


def walk(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k not in a:
                out["only_b"].append(f"{path}/{k}")
            elif k not in b:
                out["only_a"].append(f"{path}/{k}")
            else:
                walk(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out["shape"].append(f"{path}: length {len(a)} vs {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        out["n"] += 1
        if math.isnan(a) and math.isnan(b):
            return
        d = abs(a - b) if not (math.isnan(a) or math.isnan(b)) else float("inf")
        if d > out["tol"]:
            out["bad"] += 1
            if len(out["examples"]) < 5:
                out["examples"].append(f"{path}: {a!r} vs {b!r}")
        out["max"] = max(out["max"], d)
    else:
        out["n"] += 1
        if a != b:
            out["bad"] += 1
            if len(out["examples"]) < 5:
                out["examples"].append(f"{path}: {a!r} vs {b!r}")


def compare(a, b, keys=None, tol=0.0):
    rows = {}
    for k in (keys or sorted(set(a) & set(b))):
        out = dict(n=0, max=0.0, bad=0, only_a=[], only_b=[], shape=[], examples=[], tol=tol)
        walk(a[k], b[k], k, out)
        rows[k] = out
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a"); ap.add_argument("b"); ap.add_argument("--keys"); ap.add_argument("--tol", type=float, default=0.0)
    x = ap.parse_args()
    A = json.load(open(x.a)); B = json.load(open(x.b))
    rows = compare(A, B, x.keys.split(",") if x.keys else None, x.tol)
    bad = 0
    for k, o in rows.items():
        print(f"{k:24s} leaves {o['n']:7d}  max |diff| {o['max']:.3e}  differing {o['bad']:5d}  only-in-first {len(o['only_a'])}  only-in-second {len(o['only_b'])}  shape {len(o['shape'])}")
        for e in o["examples"] + o["only_a"][:2] + o["only_b"][:2] + o["shape"][:2]:
            print("    ", e)
        bad += o["bad"] + len(o["only_a"]) + len(o["only_b"]) + len(o["shape"])
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
