#!/usr/bin/env python
"""Build a self-contained PRIVATE Kaggle CPU kernel for the C2 runner (cf. scripts/build_kernel.py).  The code (pyproject, src, tests, scripts/c2_run.py)
and the noise assets (R_table.csv + dev-set resid_dev__*.npz) are embedded as a base64 tar.gz; the tarball sha256 is printed in the kernel log.
Only the GSDC 2020 development dataset is attached (dataset_sources); no competition data.
  python scripts/c2_build_kernel.py runs/c2_pilot_20261024/k_a --slug coast-c2-pilot-a --mode pilot --seeds 0 1 --drives 0 1 2 3 4 5 6 7 8
Assets: --resid-dir (default runs/wls_20261024/out2/wls_out; only resid_dev__* are taken), --rtable (default runs/r_est_20261024/R_table.csv)."""
import argparse, base64, hashlib, io, json, sys, tarfile, textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
USER = "YOUR_KAGGLE_USERNAME"
DATASET = "google/android-smartphones-high-accuracy-datasets"

KERNEL = '''\
import base64, glob, hashlib, io, os, platform, subprocess, sys, tarfile, time
BLOB = """
{blob}
"""
WORK = "/kaggle/working"
CODE = os.path.join(WORK, "code")
raw = base64.b64decode("".join(BLOB.split()))
print("code tarball sha256", hashlib.sha256(raw).hexdigest(), "bytes", len(raw), flush=True)
os.makedirs(CODE, exist_ok=True)
tarfile.open(fileobj=io.BytesIO(raw)).extractall(CODE)
print("python", platform.python_version(), "cpus", os.cpu_count(), flush=True)
hits = glob.glob("/kaggle/input/**/training/*/*_GnssLog.txt", recursive=True)
assert hits, "dataset not mounted"
RAW = os.path.dirname(os.path.dirname(os.path.dirname(hits[0])))
print("raw root", RAW, "gnsslogs", len(hits), flush=True)
DRIVES = {drives}
_r = subprocess.run([sys.executable, "-c", "import sys, json; sys.path.insert(0, sys.argv[1]); from coast import c2; print(json.dumps(c2.list_drives()))", os.path.join(CODE, "src")],
                    env=dict(os.environ, COAST_RAW=RAW), capture_output=True, text=True)
import json
_live = json.loads(_r.stdout.strip().splitlines()[-1]) if _r.returncode == 0 else None
assert _live == DRIVES, ("drive list mismatch", _live, DRIVES)
print("drive list verified:", len(DRIVES), "drives", flush=True)
env = dict(os.environ, COAST_RAW=RAW, COAST_DERIVED="/tmp/coast_derived", PYTHONPATH=os.path.join(CODE, "src"))
t = time.time()
r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "--continue-on-collection-errors", "tests"], cwd=CODE, env=env, capture_output=True, text=True)
open(os.path.join(WORK, "pytest.txt"), "w").write(r.stdout + r.stderr)
print("pytest exit", r.returncode, "%.0fs" % (time.time() - t)); print(r.stdout[-400:], flush=True)
t = time.time()
cmd = [sys.executable, os.path.join(CODE, "scripts", "c2_run.py"), "--out", os.path.join(WORK, "c2_out"), "--assets", os.path.join(CODE, "assets"),
       "--workers", "{workers}", "--mode", "{mode}", "--max-hours", "{maxh}", "--seeds"] + {seeds} + ["--tend", "{tend}"] + {extra}
print(" ".join(cmd), flush=True)
r = subprocess.run(cmd, cwd=CODE, env=env)
print("c2 exit", r.returncode, "wall %.0fs" % (time.time() - t), flush=True)
'''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--slug", required=True)
    ap.add_argument("--mode", choices=["pilot", "baseline", "g0match", "formal", "repilot", "repilot_null", "dryrun"], default="pilot")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1]); ap.add_argument("--drives", type=int, nargs="*", default=[])
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--tend", type=float, default=1500.0); ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--max-hours", type=float, default=11.0, help="soft deadline inside the kernel (Kaggle hard limit 12 h)")
    ap.add_argument("--resid-dir", default=str(ROOT / "runs/wls_20261024/out2/wls_out")); ap.add_argument("--rtable", default=str(ROOT / "runs/r_est_20261024/R_table.csv"))
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT / "src"))
    from coast import c2
    DRIVES_FROZEN = c2.list_drives()           # local dev-set drive list, hard-coded into the kernel and verified there at start-up
    assert len(DRIVES_FROZEN) == 17, DRIVES_FROZEN
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        def filt(ti):
            ti.uid = ti.gid = 0; ti.uname = ti.gname = ""; ti.mtime = 0
            return None if "__pycache__" in ti.name or ti.name.endswith(".pyc") else ti
        for rel in ["pyproject.toml", "src", "tests", "scripts/c2_run.py"]:
            tf.add(ROOT / rel, arcname=rel, filter=filt)
        res = sorted(Path(a.resid_dir).glob("resid_dev__*.npz"))
        assert len(res) == 21, f"expected 21 dev residual files, found {len(res)}"      # dev set only: resid_conf__* (confirmation) is never packed
        import numpy as np
        bio = io.BytesIO()
        np.savez_compressed(bio, **{f.stem[len("resid_dev__"):]: np.load(f)["e_span"].astype(np.float32) for f in res})   # only the WLS-SPAN residual, float32
        ti = tarfile.TarInfo("assets/resid_dev_espan.npz"); ti.size = len(bio.getvalue()); tf.addfile(ti, io.BytesIO(bio.getvalue()))
        tf.add(a.rtable, arcname="assets/R_table.csv", filter=filt)
    raw = buf.getvalue()
    extra = (["--drives"] + [str(i) for i in a.drives] if a.drives else []) + (["--smoke"] if a.smoke else [])
    blob = "\n".join(textwrap.wrap(base64.b64encode(raw).decode(), 100))
    (out / "kernel.py").write_text(KERNEL.format(blob=blob, workers=a.workers, mode=a.mode, seeds=repr([str(s) for s in a.seeds]), tend=a.tend, extra=repr(extra), maxh=a.max_hours, drives=repr(DRIVES_FROZEN)))
    meta = dict(id=f"{USER}/{a.slug}", title=a.slug, code_file="kernel.py", language="python", kernel_type="script", is_private=True,
                enable_gpu=False, enable_tpu=False, enable_internet=False, dataset_sources=[DATASET], competition_sources=[], kernel_sources=[], model_sources=[])
    (out / "kernel-metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("tarball sha256", hashlib.sha256(raw).hexdigest(), len(raw), "bytes")


if __name__ == "__main__":
    main()
