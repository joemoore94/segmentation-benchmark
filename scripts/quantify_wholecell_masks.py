"""Quantify the whole-cell NN masks into SpatialData objects.

Reads the masks segimg's run_cellpose_cyto3.py and
run_mesmer_wholecell.py already wrote and quantifies them -- those scripts
used to do this inline themselves (Cellpose cyto3 always did; Mesmer
whole-cell only if segbench happened to be importable in the mesmer conda
env, via a try/except ImportError). Quantification is unconditionally this
repo's job now.

Usage::

    conda run -n segcore python scripts/quantify_wholecell_masks.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from segbench.segcore.build import build_spatialdata_object
from segbench.segcore.quantify import PIXEL_SIZE, load_mask, quantify_cells

ROI_DIR = Path("data/processed/roi")

MASK_PATHS = {
    "cellpose_cyto3": ROI_DIR / "masks_cellpose_cyto3.tif",
    "cellpose_cyto3_eosin": ROI_DIR / "masks_cellpose_cyto3_eosin.tif",
    "cellpose_cyto3_density": ROI_DIR / "masks_cellpose_cyto3_density.tif",
    "mesmer_wholecell_eosin": ROI_DIR / "mesmer_wholecell_eosin" / "mask.tif",
    "mesmer_wholecell_density": ROI_DIR / "mesmer_wholecell_density" / "mask.tif",
}


def main() -> None:
    transcripts = pd.read_parquet(ROI_DIR / "transcripts_baysor.parquet")
    print(f"transcripts: {len(transcripts)} rows")

    for method, mask_path in MASK_PATHS.items():
        mask = load_mask(mask_path)
        adata = quantify_cells(mask, transcripts, pixel_size=PIXEL_SIZE)
        build_spatialdata_object(adata, method, mask=mask)

        n_tx = int(adata.X.sum())
        median_tx = float(pd.Series(adata.X.sum(axis=1)).median())
        print(f"{method}: {adata.n_obs} cells, median {median_tx:.0f} tx/cell, "
              f"capture {n_tx / len(transcripts):.1%} -> data/spatialdata/{method}.zarr")


if __name__ == "__main__":
    main()
