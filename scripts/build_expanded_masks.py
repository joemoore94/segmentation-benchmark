"""Geometric expansion of a detector's nuclear mask by a fixed radius.

Each nucleus mask is dilated outward by ``--distance-um`` (skimage
expand_labels); overlapping expansions meet at the midpoint. Consolidates
what were two separate implementations (build_expanded_adatas.py's CellPose
10/20um case, and build_missing_factorial_adatas.py's generalized version
for StarDist/Mesmer/10x Ranger) into one script parameterized over detector
and distance. Neither original wrote the expanded mask to disk (it went
straight into quantify_cells in-memory) - this repo boundary requires
materializing it as a file for segcore to consume.
Quantifying the mask into a per-cell table is that repo's job, not this
one's.

Reads:  data/processed/roi/masks_<detector>.tif (mesmer: mesmer_out/mask.tif, may be 4D)
Writes: data/processed/roi/masks_<detector>_exp<distance>um.tif

Usage::

    conda run -n segimg python scripts/build_expanded_masks.py --detector cellpose --distance-um 10
    conda run -n segimg python scripts/build_expanded_masks.py --detector stardist --distance-um 20
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import tifffile
from skimage.segmentation import expand_labels

from segbench.segimg.io import PIXEL_SIZE, ROI_DIR

SEED_MASK_PATHS = {
    "cellpose": ROI_DIR / "masks_cellpose.tif",
    "stardist": ROI_DIR / "masks_stardist.tif",
    "mesmer": ROI_DIR / "mesmer_out" / "mask.tif",
    "10x_ranger": ROI_DIR / "masks_10x_ranger.tif",
}


def load_mask(path: Path) -> np.ndarray:
    raw = tifffile.imread(path)
    if raw.ndim == 4:
        raw = raw[0, ..., 0]
    return raw.astype(np.int32)


def main(detector: str, distance_um: float) -> None:
    mask = load_mask(SEED_MASK_PATHS[detector])
    print(f"{detector} mask shape: {mask.shape}, labels: {mask.max()}")

    radius_px = distance_um / PIXEL_SIZE
    expanded = expand_labels(mask, distance=radius_px)
    print(f"  expand_labels done: {(expanded > 0).sum()} foreground pixels "
          f"({(expanded > 0).mean():.1%} of ROI)")

    out_path = ROI_DIR / f"masks_{detector}_exp{distance_um:.0f}um.tif"
    tifffile.imwrite(out_path, expanded.astype(np.int32))
    print(f"  Saved {out_path.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--detector", required=True, choices=list(SEED_MASK_PATHS))
    parser.add_argument("--distance-um", required=True, type=float)
    args = parser.parse_args()
    main(args.detector, args.distance_um)
