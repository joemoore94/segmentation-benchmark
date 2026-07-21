"""Run CellPose cyto3 whole-cell model on DAPI and optional second channel.

Three modes:
  --dapi-only     DAPI as single grayscale input (no cytoplasm channel)
  --eosin         DAPI (nuclear) + eosin from H&E (cytoplasm)
  --density       DAPI (nuclear) + transcript density heatmap (cytoplasm)

Each mode produces a whole-cell label mask. Quantifying it into a per-cell
table is segcore's job, not this repo's.

Usage::

    conda run -n segimg python scripts/run_cellpose_cyto3.py --dapi-only
    conda run -n segimg python scripts/run_cellpose_cyto3.py --eosin
    conda run -n segimg python scripts/run_cellpose_cyto3.py --density
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import tifffile

from segbench.segimg.io import ROI_DIR
from segbench.segimg.segmentation.cellpose_run import run_cellpose


def load_and_normalize(path: Path) -> np.ndarray:
    img = tifffile.imread(path).astype(np.float32)
    p995 = np.percentile(img[img > 0], 99.5) if (img > 0).any() else 1.0
    return np.clip(img, 0, p995) / p995


def main() -> None:
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--dapi-only", action="store_true")
    group.add_argument("--eosin", action="store_true")
    group.add_argument("--density", action="store_true")
    args = parser.parse_args()

    dapi = load_and_normalize(ROI_DIR / "dapi.tif")
    print(f"DAPI: {dapi.shape}, range [{dapi.min():.3f}, {dapi.max():.3f}]")

    if args.dapi_only:
        image = dapi
        channels = [0, 0]
        suffix = "cyto3"
    elif args.eosin:
        eosin = load_and_normalize(ROI_DIR / "eosin.tif")
        print(f"Eosin: {eosin.shape}, range [{eosin.min():.3f}, {eosin.max():.3f}]")
        image = np.stack([eosin, dapi], axis=-1)
        channels = [1, 2]
        suffix = "cyto3_eosin"
    else:
        density = load_and_normalize(ROI_DIR / "density_heatmap.tif")
        print(f"Density: {density.shape}, range [{density.min():.3f}, {density.max():.3f}]")
        image = np.stack([density, dapi], axis=-1)
        channels = [1, 2]
        suffix = "cyto3_density"

    print(f"\nRunning CellPose cyto3 ({suffix})...")
    print(f"  Input shape: {image.shape}, channels={channels}")

    t0 = time.time()
    masks = run_cellpose(image, model_type="cyto3", channels=channels, gpu=False)
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s - {masks.max()} cells detected")

    mask_path = ROI_DIR / f"masks_cellpose_{suffix}.tif"
    tifffile.imwrite(mask_path, masks)
    print(f"  Saved mask: {mask_path.name}")


if __name__ == "__main__":
    main()
