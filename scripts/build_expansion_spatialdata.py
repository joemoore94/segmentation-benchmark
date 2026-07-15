"""Quantify a geometrically-expanded or watershed-expanded mask into a SpatialData object.

Consolidates two scripts that had near-identical bodies (read mask -> read
transcripts parquet -> quantify_cells() -> build_spatialdata_object() ->
print capture-rate summary), differing only in mask-filename derivation:
  build_expanded_spatialdata.py  -> --variant expanded --distance-um {10,20}
  build_watershed_spatialdata.py -> --variant watershed

The watershed variant carries a pre-existing naming quirk: the nuclear
detector's own key is "10x_ranger", but watershed-from-that-detector is
"watershed_10x", not "watershed_10x_ranger" (unlike stardist/mesmer, where
the watershed key does match the detector key) -- masks_watershed_10x.tif
and adata_watershed_10x.h5ad predate this migration and are named that way.

Usage::

    conda run -n segcore python scripts/build_expansion_spatialdata.py --variant expanded --detector cellpose --distance-um 10
    conda run -n segcore python scripts/build_expansion_spatialdata.py --variant watershed --detector 10x_ranger
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import tifffile

from segbench.segcore.build import build_spatialdata_object
from segbench.segcore.quantify import PIXEL_SIZE, quantify_cells

ROI_DIR = Path("data/processed/roi")

EXPANDED_DETECTORS = ["cellpose", "stardist", "mesmer", "10x_ranger"]
WATERSHED_MASK_SUFFIX = {"10x_ranger": "10x", "stardist": "stardist", "mesmer": "mesmer"}


def _mask_path_and_method(
    variant: str, detector: str, distance_um: float | None
) -> tuple[Path, str]:
    if variant == "expanded":
        if detector not in EXPANDED_DETECTORS:
            raise ValueError(f"unknown detector {detector!r} for --variant expanded")
        if distance_um is None:
            raise ValueError("--distance-um is required for --variant expanded")
        method = f"{detector}_exp{distance_um:.0f}um"
        return ROI_DIR / f"masks_{method}.tif", method
    if variant == "watershed":
        if detector not in WATERSHED_MASK_SUFFIX:
            raise ValueError(f"unknown detector {detector!r} for --variant watershed")
        method = f"watershed_{WATERSHED_MASK_SUFFIX[detector]}"
        return ROI_DIR / f"masks_{method}.tif", method
    raise ValueError(f"unknown variant: {variant}")


def main(variant: str, detector: str, distance_um: float | None) -> None:
    mask_path, method = _mask_path_and_method(variant, detector, distance_um)
    mask = tifffile.imread(mask_path)
    transcripts = pd.read_parquet(ROI_DIR / "transcripts_baysor.parquet")

    adata = quantify_cells(mask, transcripts, pixel_size=PIXEL_SIZE)
    build_spatialdata_object(adata, method, mask=mask)

    n_tx = int(adata.X.sum())
    print(f"{method}: {adata.n_obs} cells, {n_tx} transcripts "
          f"({n_tx / len(transcripts):.1%} capture) -> data/spatialdata/{method}.zarr")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", required=True, choices=["expanded", "watershed"])
    parser.add_argument("--detector", required=True,
                         choices=["cellpose", "stardist", "mesmer", "10x_ranger"])
    parser.add_argument("--distance-um", type=float, default=None,
                         help="required for --variant expanded, ignored for --variant watershed")
    args = parser.parse_args()
    main(args.variant, args.detector, args.distance_um)
