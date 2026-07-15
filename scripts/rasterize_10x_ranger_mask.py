"""Rasterize 10x Ranger nuclear boundaries into a label mask.

10x Ranger's nuclear segmentation is shipped as polygon vertices
(``nucleus_boundaries.parquet``), not a label image, but the factorial
design (geometric/Voronoi/watershed expansion, Baysor nuclear priors) needs
a pixel mask like the other three detectors. This rasterizes each nucleus
polygon with ``skimage.draw.polygon`` and assigns sequential integer labels.

Reads:  data/processed/roi/nucleus_boundaries.parquet
        data/processed/roi/dapi.tif (for output shape)
Writes: data/processed/roi/masks_10x_ranger.tif

Usage::

    conda run -n segimg python scripts/rasterize_10x_ranger_mask.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import tifffile
from skimage.draw import polygon

from segbench.segimg.io import PIXEL_SIZE, ROI_DIR


def main() -> None:
    dapi_shape = tifffile.imread(ROI_DIR / "dapi.tif").shape
    boundaries = pd.read_parquet(ROI_DIR / "nucleus_boundaries.parquet")
    print(f"loaded {boundaries['cell_id'].nunique()} nucleus polygons, mask shape {dapi_shape}")

    mask = np.zeros(dapi_shape, dtype=np.int32)
    for label, (_, poly) in enumerate(boundaries.groupby("cell_id", sort=False), start=1):
        rows = (poly["vertex_y"].to_numpy() / PIXEL_SIZE)
        cols = (poly["vertex_x"].to_numpy() / PIXEL_SIZE)
        rr, cc = polygon(rows, cols, shape=dapi_shape)
        mask[rr, cc] = label

    out_path = ROI_DIR / "masks_10x_ranger.tif"
    tifffile.imwrite(out_path, mask)
    print(f"rasterized {mask.max()} nuclei -> {out_path}")


if __name__ == "__main__":
    main()
