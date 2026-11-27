"""Export the submission figure files for paper A from the vector PDFs that the current draft uses.

Which figure is which is read from the draft itself: every line `![Fig. N](fig/<name>.png)` in the draft names the
figure; the vector source is the sibling `fig/<name>.pdf` written by the plotting scripts (make_figs_*.py).
So the submission files always follow the figures that the current draft shows.

Note for the public release: the draft named below is not part of this repository, so the script is kept as a record of how the
submission files were made and cannot be run here without them.

Output (overwrites the derived files):
  paper_A/submission_figs/FigN.eps   vector EPS, fonts embedded (pdftocairo -eps, as the 2026-11-06 files)
  paper_A/submission_figs/FigN.tif   600 dpi, 8-bit RGB, LZW (pdftocairo -tiff)

Journal artwork rules followed: EPS for vector graphics with fonts embedded;
combination art at least 600 dpi; RGB, 8 bits per channel; file names Fig1.eps etc.
Transparent areas are flattened onto white (pdftocairo default).

Tools: pdftocairo (poppler). Optional checks use PIL from the project venv.
Run:   python -I scripts/export_submission_figs.py
"""
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DPI = 600
PAPERS = {
    "A": dict(draft=ROOT / "paper_A/draft_A_v9.md", out=ROOT / "paper_A/submission_figs", formats=("eps", "tif")),
}
FIG_RE = re.compile(r"^!\[Fig\. (\d+)\]\((fig/[^)]+)\.png\)\s*$")


def figures(draft):
    """{fig number: vector pdf} from the image lines of the draft."""
    figs = {}
    for ln in draft.read_text().splitlines():
        m = FIG_RE.match(ln)
        if m:
            n = int(m.group(1))
            assert n not in figs, f"Fig. {n} appears twice in {draft}"
            pdf = draft.parent / f"{m.group(2)}.pdf"
            assert pdf.exists(), f"vector source missing: {pdf}"
            figs[n] = pdf
    assert sorted(figs) == list(range(1, len(figs) + 1)), f"figure numbers not 1..n in {draft}: {sorted(figs)}"
    return figs


def run(cmd):
    subprocess.run(cmd, check=True)


def export(pdf, out_dir, n, formats, tmp):
    written = []
    for fmt in formats:
        dst = out_dir / f"Fig{n}.{fmt}"
        stem = Path(tmp) / f"Fig{n}"
        if fmt == "eps":
            run(["pdftocairo", "-eps", str(pdf), str(stem) + ".eps"])
            src = Path(str(stem) + ".eps")
        else:   # tif / tiff: pdftocairo -singlefile writes <stem>.tif
            run(["pdftocairo", "-tiff", "-r", str(DPI), "-tiffcompression", "lzw", "-singlefile", str(pdf), str(stem)])
            src = Path(str(stem) + ".tif")
        shutil.move(str(src), dst)
        written.append(dst)
    return written


def check(path, pdf):
    """Verify what was written: TIFF size, dpi, mode, compression; EPS bounding box and embedded fonts."""
    if path.suffix in (".tif", ".tiff"):
        from PIL import Image
        with Image.open(path) as im:
            w_in, h_in = pdf_size_in(pdf)
            exp = (round(w_in * DPI), round(h_in * DPI))
            dpi = tuple(round(float(v)) for v in im.info.get("dpi", (0, 0)))
            comp = im.info.get("compression")
            ok = (abs(im.size[0] - exp[0]) <= 1 and abs(im.size[1] - exp[1]) <= 1 and dpi == (DPI, DPI)
                  and im.mode == "RGB" and comp == "tiff_lzw")
            return ok, f"{im.size[0]}x{im.size[1]} px, {dpi[0]} dpi, {im.mode}, {comp}"
    head = path.read_bytes()[:200000].decode("latin-1")
    bbox = re.search(r"%%BoundingBox: ([\d ]+)", head)
    needed = re.search(r"%%DocumentNeededResources:.*font", head)
    fonts = len(re.findall(r"%%BeginResource: font", path.read_bytes().decode("latin-1")))
    ok = head.startswith("%!PS-Adobe-3.0 EPSF-3.0") and bbox is not None and not needed and fonts > 0
    return ok, f"EPSF-3.0, BoundingBox {bbox.group(1) if bbox else '?'}, {fonts} embedded font resources"


def pdf_size_in(pdf):
    info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True, check=True).stdout
    w, h = map(float, re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", info).groups())
    return w / 72, h / 72


def main(which):
    assert shutil.which("pdftocairo") and shutil.which("pdfinfo"), "poppler-utils (pdftocairo, pdfinfo) missing"
    bad = 0
    for key in which:
        p = PAPERS[key]
        p["out"].mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory() as tmp:
            for n, pdf in sorted(figures(p["draft"]).items()):
                for dst in export(pdf, p["out"], n, p["formats"], tmp):
                    ok, msg = check(dst, pdf)
                    bad += not ok
                    print(f"{'ok ' if ok else 'BAD'} paper {key} {dst.relative_to(ROOT)} <- {pdf.relative_to(ROOT)}: {msg}")
    if bad:
        sys.exit(f"{bad} file(s) failed the checks")


if __name__ == "__main__":
    main([a for a in sys.argv[1:] if a in PAPERS] or list(PAPERS))
