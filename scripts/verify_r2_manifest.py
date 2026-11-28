#!/usr/bin/env python
"""Check the freeze manifest of Run 2 in a public checkout.

  python -I scripts/verify_r2_manifest.py

Checks, with the standard library only:
  1. the SHA-256 of research/phase3/stage6/R2_FREEZE_MANIFEST.json against the value committed on its own in
     R2_FREEZE_SHA256.txt (commit 0004d56) and against the value written in this script;
  2. every entry of the manifest ("files", 37 entries): one line each,
       OK        the file is present and has the frozen SHA-256;
       ABSENT    the file is listed in the manifest but is not in this repository (reason printed): the hash list covers it,
                 the file itself is withheld;
       MISMATCH  the file is present but differs from the manifest: a real problem;
  3. the C5 manifest hash recorded inside the Run 2 manifest against research/phase3/stage5/C5_FREEZE_MANIFEST.json.
The C3 manifest and the noise-pool digest recorded in the Run 2 manifest cannot be rechecked here (the C3 manifest and the
development residuals are not shipped); they are printed as not checkable.

Exit code: 0 = every entry OK; 1 = only the documented ABSENT entries; 2 = anything else (a MISMATCH, an undocumented
absence, or a changed manifest)."""
import hashlib
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MANIFEST = "research/phase3/stage6/R2_FREEZE_MANIFEST.json"
FROZEN_SHA = "c41b4ab7febf2a742d3d37aaa3b97012f11ee95a3dc33c057fe26ea6f21b71f6"

# listed in the manifest, not shipped; value = reason
ABSENT = {
    "runs/c2_formal_20261025/merged/results_base.jsonl": "Run 1 per-run result file (per-run, per-world derived data; withheld by the data rule)",
    "runs/c2_formal_20261025/merged/results_formal.jsonl": "Run 1 per-run result file (per-run, per-world derived data; withheld by the data rule)",
    "runs/c2_velnis_20261031/out/results.jsonl": "Run 1 per-run result file of the velocity-innovation run (per-run derived data; withheld by the data rule)",
    "research/phase3/stage6/r2_regress_ref.json": "regression reference: stored per-world values of six Run 1 worlds (three drives) and per-drive window offsets (per-run derived data; withheld)",
    "research/phase3/stage6/R2_DESIGN.md": "frozen design document (not part of this snapshot; see the README)",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def main():
    code = 0
    mpath = os.path.join(ROOT, MANIFEST)
    got = sha256(mpath)
    committed = open(os.path.join(ROOT, "R2_FREEZE_SHA256.txt")).read().split()[-1]
    ok = got == FROZEN_SHA == committed
    print(f"{'OK      ' if ok else 'MISMATCH'} manifest sha256 {got}")
    print(f"         R2_FREEZE_SHA256.txt says {committed}; this script says {FROZEN_SHA}")
    if not ok:
        return 2
    man = json.load(open(mpath))
    counts = {"OK": 0, "ABSENT": 0, "MISMATCH": 0, "UNDOCUMENTED": 0}
    for rel, want in sorted(man["files"].items()):
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p):
            if rel in ABSENT:
                counts["ABSENT"] += 1
                code = max(code, 1)
                print(f"ABSENT   {rel}\n         {ABSENT[rel]}")
            else:
                counts["UNDOCUMENTED"] += 1
                code = 2
                print(f"ABSENT?  {rel}   (not documented as withheld)")
            continue
        have = sha256(p)
        if have == want:
            counts["OK"] += 1
            print(f"OK       {rel}")
        else:
            counts["MISMATCH"] += 1
            code = 2
            print(f"MISMATCH {rel}\n         frozen {want}\n         found  {have}")
    c5 = os.path.join(ROOT, "research/phase3/stage5/C5_FREEZE_MANIFEST.json")
    if os.path.exists(c5):
        same = sha256(c5) == man["c5_manifest_sha"]
        print(f"{'OK      ' if same else 'MISMATCH'} C5 manifest sha256 recorded in the Run 2 manifest")
        if not same:
            code = 2
    print("not checkable here: c3_manifest_sha (the C3 manifest is not shipped); pool_digest (needs the development residuals)")
    print(f"{len(man['files'])} entries: {counts['OK']} OK, {counts['ABSENT']} absent (documented), "
          f"{counts['UNDOCUMENTED']} absent (undocumented), {counts['MISMATCH']} mismatch; exit {code}")
    return code


if __name__ == "__main__":
    sys.exit(main())
