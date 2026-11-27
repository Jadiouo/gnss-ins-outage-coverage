#!/usr/bin/env python
"""Check the freeze manifest of the C5 second-filter check in a public checkout.

  python -I scripts/verify_manifest.py
  python -I scripts/verify_manifest.py c5

Prints one line per manifest entry:
  OK        the file has the frozen SHA-256.
  EDITED    shipped, but edited for the public release (reason printed).  The frozen hash cannot be checked for these files;
            the script checks instead that the file equals the public version recorded here.
  ABSENT    not shipped (reason printed): per-trace derived data, withheld by the data rule.
  MISMATCH  a shipped file that differs from the manifest and is not a documented edit: this is a real problem.
Also checks the manifest's own SHA-256 against the value recorded when it was frozen.  The C5 manifest also holds a digest of the
noise pool; that digest can be recomputed only from the 2020 development residuals, which are not shipped, so it is printed as not checkable.

Exit code: 0 = every entry OK; 1 = only documented deviations (EDITED, ABSENT); 2 = an undocumented mismatch, a changed
manifest, or a documented edit that does not match the recorded public version."""
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
import coast.c3_freeze as F  # noqa: E402

MANIFESTS = {
    "c5": dict(path="research/phase3/stage5/C5_FREEZE_MANIFEST.json",
               sha="427187d7261b7bacc608f4bd3d3416b8b2498f678a6657562b46cc6eb6f2561d",   # recorded at the C5 stage-1 freeze
               label="C5 second-filter check, stage 1"),
}

ABSENT = {
    "research/phase3/stage5/c5_regress_ref.json": "per-drive, per-epoch reference errors of 3 development drives from the frozen C2 outputs (per-trace derived data)",
}

# files that are shipped but differ from the frozen bytes; value = (reason, SHA-256 of the public version)
EDITED = {
    "research/phase3/stage5/C5_DESIGN.md": ("Kaggle account name replaced by YOUR_KAGGLE_USERNAME and a local path prefix of the kaggle command removed (lines 184-187 only)",
                                              "16dc1dfe787e5bc3e2f8847933f9e4fa161ef5c6701588835a08f76a75e57fb9"),
    "scripts/c5_build_kernel.py": ("Kaggle account name in line 11 replaced by YOUR_KAGGLE_USERNAME (that line only)",
                                   "130c0f724719def6189dee6836c5b2163935dd4fff2e11ad9dbcc2f4cac345b1"),
}


def check(key):
    cfg = MANIFESTS[key]
    mp = os.path.join(ROOT, cfg["path"])
    print(f"== {cfg['label']}: {cfg['path']}")
    ms = F.sha256_file(mp)
    manifest_ok = ms == cfg["sha"]
    print(f"manifest sha256 {'OK' if manifest_ok else 'MISMATCH'}  {ms}")
    m = json.load(open(mp))
    c = dict(OK=0, EDITED=0, ABSENT=0, MISMATCH=0, BAD_EDIT=0)
    for rel, sha in sorted(m["files"].items()):
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p):
            if rel in ABSENT:
                print(f"ABSENT    {rel}\n            reason: {ABSENT[rel]}"); c["ABSENT"] += 1
            else:
                print(f"MISMATCH  {rel}  (missing, undocumented)"); c["MISMATCH"] += 1
            continue
        got = F.sha256_file(p)
        if got == sha:
            print(f"OK        {rel}"); c["OK"] += 1
        elif rel in EDITED:
            why, pub = EDITED[rel]
            if got == pub:
                print(f"EDITED    {rel}\n            {why}"); c["EDITED"] += 1
            else:
                print(f"MISMATCH  {rel}  (documented as edited, but it differs from the recorded public version)"); c["BAD_EDIT"] += 1
        else:
            print(f"MISMATCH  {rel}"); c["MISMATCH"] += 1
    if m.get("pool_digest"):
        print(f"pool_digest {m['pool_digest']}: not checkable here (needs the 2020 development residual pool, not shipped)")
    print(f"entries: {len(m['files'])}  ok: {c['OK']}  edited: {c['EDITED']}  absent: {c['ABSENT']}  mismatch: {c['MISMATCH'] + c['BAD_EDIT']}")
    worst = 2 if (not manifest_ok or c["MISMATCH"] or c["BAD_EDIT"]) else (1 if (c["EDITED"] or c["ABSENT"]) else 0)
    return worst


def main(argv):
    keys = [a for a in argv if a in MANIFESTS] or list(MANIFESTS)
    worst = 0
    for k in keys:
        worst = max(worst, check(k))
        print()
    print({0: "all entries OK", 1: "only documented deviations (EDITED / ABSENT), see above",
           2: "UNDOCUMENTED MISMATCH or changed manifest"}[worst])
    return worst


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
