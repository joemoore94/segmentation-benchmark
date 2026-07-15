"""Watershed expansion from nuclear seeds on the DAPI intensity gradient.

Uses a detector's nuclear mask as seeds and the inverted, smoothed DAPI as
the landscape. Watershed basins expand from each nucleus until they meet at
intensity valleys between cells. Consolidates what were two separate
implementations (run_watershed_expansion.py, hardcoded to 10x Ranger, and
build_missing_factorial_adatas.py's generalized version for StarDist/Mesmer)
into one script parameterized over detector. Quantifying the resulting mask
into a per-cell table is segcore's job, not this repo's.

Reads:  data/processed/roi/masks_<detector>.tif (mesmer: mesmer_out/mask.tif, may be 4D)
        data/processed/roi/dapi.tif
Writes: data/processed/roi/masks_watershed_<suffix>.tif

The 10x-Ranger-seeded variant writes masks_watershed_10x.tif, not
masks_watershed_10x_ranger.tif -- a pre-existing naming quirk in this
codebase (the nuclear detector's own key is "10x_ranger", but
watershed-from-that-detector has always been "watershed_10x", unlike
stardist/mesmer where the watershed key does match the detector key).

Usage::

    conda run -n segimg python scripts/run_watershed.py --detector 10x_ranger
    conda run -n segimg python scripts/run_watershed.py --detector stardist
    conda run -n segimg python scripts/run_watershed.py --detector mesmer
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter
from skimage.segmentation import watershed

from segbench.segimg.io import ROI_DIR

SEED_MASK_PATHS = {
    "10x_ranger": ROI_DIR / "masks_10x_ranger.tif",
    "stardist": ROI_DIR / "masks_stardist.tif",
    "mesmer": ROI_DIR / "mesmer_out" / "mask.tif",
}
MASK_SUFFIX = {"10x_ranger": "10x", "stardist": "stardist", "mesmer": "mesmer"}


def load_mask(path: Path) -> np.ndarray:
    raw = tifffile.imread(path)
    if raw.ndim == 4:
        raw = raw[0, ..., 0]
    return raw.astype(np.int32)


def main(detector: str) -> None:
    print(f"Loading DAPI and {detector} nuclear mask...")
    dapi = tifffile.imread(ROI_DIR / "dapi.tif").astype(np.float32)
    seeds = load_mask(SEED_MASK_PATHS[detector])
    print(f"  DAPI: {dapi.shape}, {detector} mask: {seeds.shape}, {seeds.max()} seeds")

    dapi_smooth = gaussian_filter(dapi, sigma=2)
    landscape = -dapi_smooth

    print("Running watershed...")
    t0 = time.time()
    ws_mask = watershed(landscape, markers=seeds, compactness=0.01).astype(np.int32)
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s — {ws_mask.max()} cells")

    out_path = ROI_DIR / f"masks_watershed_{MASK_SUFFIX[detector]}.tif"
    tifffile.imwrite(out_path, ws_mask)
    print(f"  Saved {out_path.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--detector", required=True, choices=list(SEED_MASK_PATHS))
    args = parser.parse_args()
    main(args.detector)
