"""Fig. 4 (taxonomy heat map) redrawn from the UNROUNDED classification (post hoc, 2026-11-18).
Uses the unchanged drawing function fig3_heatmap() of figures/make_figs_A_extra.py, with its input pointed at
runs/taxonomy_sens_20261118/grid_long.csv (made by scripts/taxonomy_sens_unrounded.py).  The function writes into a scratch folder
first; the two files are then copied to NEW names, so the existing fig3_taxonomy_heatmap.{png,pdf} are never touched.
Run: python -I figures/make_fig4_v9.py
Output: figures/paper_A/fig3_taxonomy_heatmap_v9.{png,pdf}
"""
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures"))
import make_figs_A_extra as M

NEW_GRID = ROOT / "runs/taxonomy_sens_20261118/grid_long.csv"
DEST = ROOT / "figures" / "paper_A"


def main():
    assert NEW_GRID.exists(), NEW_GRID
    M.GRID = NEW_GRID
    DEST.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        M.OUT = Path(tmp)
        M.fig3_heatmap()
        for ext in ("png", "pdf"):
            dst = DEST / f"fig3_taxonomy_heatmap_v9.{ext}"
            shutil.copyfile(Path(tmp) / f"fig3_taxonomy_heatmap.{ext}", dst)
            print("wrote", dst)


if __name__ == "__main__":
    main()
