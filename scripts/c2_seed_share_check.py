#!/usr/bin/env python
"""Read-only helper for the 2026-11-18 crossed-seed analysis: which random draws are shared by drives that use the same seed?

Checks (no simulation, no filter run):
  1. Length of the IMU / GNSS sample grids that make_world() builds for each of the 17 formal drives, reconstructed from the cached SPAN
     files with the same formulas as src/coast/c2.py (load_truth_span, make_world).  Equal lengths mean the random streams drawn in
     synth_imu() (src/coast/synth.py:111-117) have identical shape on every drive, so a given seed gives IDENTICAL accelerometer/gyro
     biases, random walks and white noise on all drives.
  2. Donor dates (field `donor` of the base rows): how many drive pairs share a donor under the same seed.
  3. A numpy-only mechanics test: after block_bootstrap() has drawn the same number of (index, offset) pairs, the next draws
     (z noise, velocity noise) do not depend on the donor's series lengths, so they are identical across drives.
Writes runs/c2_crossed_20261118/seed_share_check.txt.
"""
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "runs/c2_formal_20261025/merged/results_formal.jsonl"
DER = ROOT / "data/derived/gsdc2020"
OUT = ROOT / "runs/c2_crossed_20261118/seed_share_check.txt"
FS_HI, TEND = 200.0, 1500.0


def main():
    base = {}
    for line in open(RES):
        r = json.loads(line)
        if r["label"] == "base" and r["setting"] == "cal":
            base[(r["drive"], r["seed"])] = r
    drives = sorted({d for d, _ in base})
    L = ["# seed-sharing check (read-only)", ""]
    ns, ncs = {}, {}
    for d in drives:
        r = base[(d, 1000)]
        g = np.load(DER / f"{d}__SPAN_{r['phone']}_10Hz.npz")["gga"]
        t0 = float(g[0, 0]) + 5.0 + r["t_off"]
        t1 = min(float(g[-1, 0]) - 5.0, t0 + TEND)
        ns[d] = len(np.arange(t0, t1, 1 / FS_HI))
        ncs[d] = len(np.arange(np.ceil(t0 + 10), np.floor(t1 - 1), 1.0))
        L.append(f"{d}  phone {r['phone']}  t_off {r['t_off']:g}  window {t1 - t0:.1f} s  IMU samples n {ns[d]}  GNSS epochs {ncs[d]}")
    L += ["", f"distinct IMU sample counts: {sorted(set(ns.values()))}; distinct GNSS epoch counts: {sorted(set(ncs.values()))}", ""]
    L.append("## donor sharing (formal base rows)")
    for s in sorted({s for _, s in base}):
        by = defaultdict(list)
        for d in drives:
            by[base[(d, s)]["donor"]].append(d)
        pairs = sum(len(v) * (len(v) - 1) // 2 for v in by.values())
        L.append(f"seed {s}: {len(by)} distinct donor dates over {len(drives)} drives; drive pairs sharing a donor: {pairs} of {len(drives) * (len(drives) - 1) // 2}")
    L += ["", "## numpy mechanics test: draws after block_bootstrap do not depend on the donor series lengths (series >= 30 samples)"]
    out = []
    for lens in ([500] * 10, [200, 900, 350, 1200, 60, 80, 700], [45] * 3 + [3000] * 20):
        rng = np.random.default_rng([1000, 7001]); i = 0
        while i < 1488:
            k = rng.integers(len(lens)); rng.integers(0, max(lens[k] - 30, 1)); i += 30
        out.append(rng.standard_normal(3).round(5).tolist())
    L.append(f"next standard_normal(3) after 50 blocks for three different donor pools: {out}; identical = {out[0] == out[1] == out[2]}")
    L.append("(this uses the same bounded-integer path; it does not use the experiment data)")
    OUT.write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
