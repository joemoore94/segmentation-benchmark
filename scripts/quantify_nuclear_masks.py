"""Quantify each nuclear detector's label mask into a SpatialData object.

All four detectors are quantified against the same qv>=20, non-control
transcript set (``transcripts_baysor.parquet``) so cell counts and per-cell
expression are directly comparable. These are the "nuclear-only" factorial
baseline (no expansion) -- per project convention they're excluded from
downstream figures past the recovery section (35-52% transcript capture),
but still built here so that recovery-stage comparisons have something to
read.

Adds 10x Ranger, which the original quantify_masks.py didn't cover (its
adata existed on disk with no committed script producing it -- the same gap
rasterize_10x_ranger_mask.py closed for the mask itself, in
segimg).

Usage::

    conda run -n segcore python scripts/quantify_nuclear_masks.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from segbench.segcore.build import build_spatialdata_object
from segbench.segcore.quantify import PIXEL_SIZE, load_mask, quantify_cells

ROI_DIR = Path("data/processed/roi")

MASK_PATHS = {
    "cellpose": ROI_DIR / "masks_cellpose.tif",
    "stardist": ROI_DIR / "masks_stardist.tif",
    "mesmer": ROI_DIR / "mesmer_out" / "mask.tif",
    "10x_ranger": ROI_DIR / "masks_10x_ranger.tif",
}


def main() -> None:
    transcripts = pd.read_parquet(ROI_DIR / "transcripts_baysor.parquet")
    print(f"transcripts: {len(transcripts)} rows")

    for method, mask_path in MASK_PATHS.items():
        mask = load_mask(mask_path)
        adata = quantify_cells(mask, transcripts, pixel_size=PIXEL_SIZE)
        build_spatialdata_object(adata, method, mask=mask)
        print(f"{method}: {adata.n_obs} cells -> data/spatialdata/{method}.zarr")


if __name__ == "__main__":
    main()
