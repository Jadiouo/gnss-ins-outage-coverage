#!/usr/bin/env python
"""Build the self-contained PRIVATE, OFFLINE Kaggle CPU kernel for C5 stage 1 (pattern: scripts/c2_build_kernel.py).  Writes kernel.py + kernel-metadata.json only; it does not push anything
and holds no credentials (the Kaggle token stays in ~/.kaggle and is used only by the `kaggle kernels push` the author runs by hand).  Embedded: pyproject, src, tests, scripts/c5_*.py, the
freeze manifest and every file the manifest lists, plus the dev-set noise pool and R_table.csv (assets).  Only the GSDC 2020 development dataset is attached; no competition data.
The kernel refuses to run formal cells unless (1) tests/test_c5_b1.py passes, (2) the regression passes, (3) the freeze manifest verifies against the sha256 given here.
  python -I scripts/c5_build_kernel.py runs/c5_stage1/k --slug coast-c5-stage1 --manifest-sha <sha256 recorded at the freeze>"""
import argparse, base64, hashlib, io, json, sys, tarfile, textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
USER = "YOUR_KAGGLE_USERNAME"
DATASET = "google/android-smartphones-high-accuracy-datasets"
MANIFEST = "research/phase3/stage5/C5_FREEZE_MANIFEST.json"

KERNEL = '''\
import base64, glob, hashlib, io, json, os, platform, subprocess, sys, tarfile, time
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
_live = json.loads(_r.stdout.strip().splitlines()[-1]) if _r.returncode == 0 else None
assert _live == DRIVES, ("drive list mismatch", _live, DRIVES)
print("drive list verified:", len(DRIVES), "drives", flush=True)
env = dict(os.environ, COAST_RAW=RAW, COAST_DERIVED="/tmp/coast_derived", PYTHONPATH=os.path.join(CODE, "src"))
ASSETS = os.path.join(CODE, "assets")
RUN = os.path.join(CODE, "scripts", "c5_run.py")
# gate 1: the C5 tests must pass before any cell is run
t = time.time()
r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests/test_c5_b1.py"], cwd=CODE, env=env, capture_output=True, text=True)
open(os.path.join(WORK, "pytest.txt"), "w").write(r.stdout + r.stderr)
print("pytest exit", r.returncode, "%.0fs" % (time.time() - t)); print(r.stdout[-400:], flush=True)
if r.returncode != 0:
    print("TESTS FAILED -- no cell was run", flush=True); sys.exit(3)
# gate 2: regression against the stored C2 baseline (same process bitwise, stored tolerance, window offset)
r = subprocess.run([sys.executable, RUN, "--mode", "regress", "--out", os.path.join(WORK, "c5_regress"), "--assets", ASSETS, "--workers", "1"], cwd=CODE, env=env)
print("regression exit", r.returncode, flush=True)
if r.returncode != 0:
    print("REGRESSION FAILED -- no cell was run", flush=True); sys.exit(4)
# gate 3 is inside c5_run.py (--manifest-sha): the formal modes refuse to start unless the freeze manifest and the noise-pool digest verify
for mode, out, maxh in (("formal", "c5_formal", {maxh_formal}), ("baseline", "c5_baseline", {maxh_base})):
    t = time.time()
    cmd = [sys.executable, RUN, "--mode", mode, "--out", os.path.join(WORK, out), "--assets", ASSETS, "--workers", "{workers}", "--max-hours", str(maxh),
           "--manifest", os.path.join(CODE, "{manifest}"), "--manifest-sha", "{manifest_sha}"]
    print(" ".join(cmd), flush=True)
    r = subprocess.run(cmd, cwd=CODE, env=env)
    print("c5 %s exit" % mode, r.returncode, "wall %.0fs" % (time.time() - t), flush=True)
    if r.returncode != 0 and mode == "formal":
        print("formal run did not finish cleanly; baseline-only cells are still run", flush=True)
'''


def build_metadata(slug):
    return dict(id=f"{USER}/{slug}", title=slug, code_file="kernel.py", language="python", kernel_type="script", is_private=True,
                enable_gpu=False, enable_tpu=False, enable_internet=False, dataset_sources=[DATASET], competition_sources=[], kernel_sources=[], model_sources=[])


def render_kernel(blob, drives, workers, maxh, manifest_sha):
    return KERNEL.format(blob=blob, drives=repr(list(drives)), workers=workers, maxh_formal=round(maxh * 0.75, 2), maxh_base=round(maxh * 0.2, 2), manifest=MANIFEST, manifest_sha=manifest_sha)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--slug", required=True); ap.add_argument("--manifest-sha", required=True)
    ap.add_argument("--manifest-file", default=str(ROOT / MANIFEST), help="manifest to embed (default: the frozen one; a scratch manifest is only for build dry-runs, the kernel then refuses to run formal cells)")
    ap.add_argument("--workers", type=int, default=4); ap.add_argument("--max-hours", type=float, default=11.0, help="total soft deadline inside the kernel (Kaggle hard limit 12 h)")
    ap.add_argument("--resid-dir", default=str(ROOT / "runs/wls_20261024/out2/wls_out")); ap.add_argument("--rtable", default=str(ROOT / "runs/r_est_20261024/R_table.csv"))
    a = ap.parse_args()
    if a.workers > 4:
        sys.exit("at most 4 workers")
    out = Path(a.out).resolve()
    if ROOT not in out.parents:
        sys.exit("output must be inside the project folder")
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT / "src"))
    from coast import c2
    drives = c2.list_drives(); assert len(drives) == 17, drives
    man = json.load(open(a.manifest_file))
    import numpy as np
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        def filt(ti):
            ti.uid = ti.gid = 0; ti.uname = ti.gname = ""; ti.mtime = 0
            return None if "__pycache__" in ti.name or ti.name.endswith(".pyc") else ti
        for rel in ["pyproject.toml", "src", "tests"] + sorted(man["files"]):
            tf.add(ROOT / rel, arcname=rel, filter=filt)
        tf.add(a.manifest_file, arcname=MANIFEST, filter=filt)
        res = sorted(Path(a.resid_dir).glob("resid_dev__*.npz")); assert len(res) == 21, f"expected 21 dev residual files, found {len(res)}"      # dev set only
        bio = io.BytesIO(); np.savez_compressed(bio, **{f.stem[len("resid_dev__"):]: np.load(f)["e_span"].astype(np.float32) for f in res})
        ti = tarfile.TarInfo("assets/resid_dev_espan.npz"); ti.size = len(bio.getvalue()); tf.addfile(ti, io.BytesIO(bio.getvalue()))
        tf.add(a.rtable, arcname="assets/R_table.csv", filter=filt)
    raw = buf.getvalue()
    blob = "\n".join(textwrap.wrap(base64.b64encode(raw).decode(), 100))
    (out / "kernel.py").write_text(render_kernel(blob, drives, a.workers, a.max_hours, a.manifest_sha))
    (out / "kernel-metadata.json").write_text(json.dumps(build_metadata(a.slug), indent=2) + "\n")
    print("tarball sha256", hashlib.sha256(raw).hexdigest(), len(raw), "bytes; NOT pushed")


if __name__ == "__main__":
    main()
