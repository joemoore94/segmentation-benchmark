"""Run Mesmer whole-cell segmentation with eosin or density as membrane channel.

Quantifying the resulting mask into a per-cell table is
segcore's job, not this repo's — this script only writes
``mask.tif``.

Usage::

    conda run -n mesmer python scripts/run_mesmer_wholecell.py --eosin
    conda run -n mesmer python scripts/run_mesmer_wholecell.py --density
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import tifffile

from segbench.segimg.segmentation.mesmer_run import run_mesmer_inprocess

DATA_DIR = Path("data/processed/roi")
IMAGE_MPP = 0.2125


def main() -> None:
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--eosin", action="store_true")
    group.add_argument("--density", action="store_true")
    args = parser.parse_args()

    if args.eosin:
        membrane_file = "eosin.tif"
        out_dir = "mesmer_wholecell_eosin"
    else:
        membrane_file = "density_heatmap.tif"
        out_dir = "mesmer_wholecell_density"

    nuclear = tifffile.imread(DATA_DIR / "dapi.tif").astype(np.float32)
    membrane = tifffile.imread(DATA_DIR / membrane_file).astype(np.float32)
    print(f"Nuclear: {nuclear.shape}, Membrane ({membrane_file}): {membrane.shape}")

    mask = run_mesmer_inprocess(nuclear, membrane, "whole-cell", IMAGE_MPP)
    print(f"Mesmer whole-cell done — {mask.max()} cells detected")

    out_path = DATA_DIR / out_dir
    out_path.mkdir(parents=True, exist_ok=True)
    mask_file = out_path / "mask.tif"
    tifffile.imwrite(mask_file, mask)
    print(f"Saved mask: {mask_file}")


if __name__ == "__main__":
    main()
