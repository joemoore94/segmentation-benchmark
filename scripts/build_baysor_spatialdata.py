"""Merge tiled Baysor output into a per-cell SpatialData object, any variant.

Consolidates four scripts that had byte-for-byte identical merge logic
(core-region partitioning + transcript_id dedup across overlapping tile
padding + b'GENENAME' -> GENENAME cleanup), differing only in which tiles
directory they read and what they named the output:
  build_baysor_adata.py               -> --variant plain
  build_baysor_prior_adata.py         -> --variant prior
  build_baysor_conf_adata.py          -> --variant conf --confidence {0.5,0.8,1.0}
  build_baysor_nuclear_prior_adata.py -> --variant nuclear_prior --nuclear-prior-detector {stardist,mesmer}

Each tile in <tiles_dir>/<name>/segmentation.csv was run on a padded
~1.05mm x 1.05mm region (see segimg's tile_transcripts.py).
For each tile, this keeps only cells whose centroid (mean molecule position)
falls within that tile's non-padded "core" region -- the 4 cores exactly
partition the full 2mm x 2mm ROI, so this gives one cell per physical
location with no double-counting, while each kept cell still has its full
set of assigned molecules (including any in the tile's padding).

Usage::

    conda run -n segcore python scripts/build_baysor_spatialdata.py --variant plain
    conda run -n segcore python scripts/build_baysor_spatialdata.py --variant prior
    conda run -n segcore python scripts/build_baysor_spatialdata.py --variant conf --confidence 0.5
    conda run -n segcore python scripts/build_baysor_spatialdata.py --variant nuclear_prior --nuclear-prior-detector stardist
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from segbench.segcore.build import build_spatialdata_object
from segbench.segcore.quantify import quantify_baysor

ROI_DIR = Path("data/processed/roi")
GENE_RE = r"^b'(.*)'$"


def _conf_label(confidence: float) -> str:
    return f"c{int(confidence * 10):02d}"


def _tiles_dir_and_method(
    variant: str, confidence: float | None, detector: str | None
) -> tuple[Path, str]:
    if variant == "plain":
        return ROI_DIR / "baysor_tiles", "baysor"
    if variant == "prior":
        return ROI_DIR / "baysor_prior_tiles", "baysor_prior"
    if variant == "conf":
        if confidence is None:
            raise ValueError("--confidence is required for --variant conf")
        label = _conf_label(confidence)
        return ROI_DIR / f"baysor_prior_{label}_tiles", f"baysor_prior_{label}"
    if variant == "nuclear_prior":
        if detector is None:
            raise ValueError("--nuclear-prior-detector is required for --variant nuclear_prior")
        return (
            ROI_DIR / f"baysor_{detector}_prior_c10_tiles",
            f"baysor_{detector}_prior_c10",
        )
    raise ValueError(f"unknown variant: {variant}")


def main(variant: str, confidence: float | None, detector: str | None) -> None:
    tiles_dir, method = _tiles_dir_and_method(variant, confidence, detector)

    with open(tiles_dir / "manifest.json") as f:
        manifest = json.load(f)

    tables = []
    for name, info in manifest.items():
        seg = pd.read_csv(tiles_dir / name / "segmentation.csv")
        seg["gene"] = seg["gene"].str.replace(GENE_RE, r"\1", regex=True)

        assigned = seg.dropna(subset=["cell"])
        centroids = assigned.groupby("cell")[["x", "y"]].mean()
        core_x, core_y = info["core_x"], info["core_y"]
        core_cells = centroids.index[
            centroids["x"].between(*core_x) & centroids["y"].between(*core_y)
        ]

        tile_table = assigned[assigned["cell"].isin(core_cells)].copy()
        tile_table["cell"] = name + "_" + tile_table["cell"].astype(str)
        tables.append(tile_table)
        print(f"{name}: {len(core_cells)} core cells, "
              f"{len(tile_table)} assigned molecules")

    merged = pd.concat(tables, ignore_index=True)
    # A transcript in the overlap band between two tiles can be assigned to a
    # core cell in both tiles' outputs; keep only the first occurrence so it's
    # not double-counted in the merged totals.
    before = len(merged)
    merged = merged.drop_duplicates(subset="transcript_id", keep="first")
    print(f"dropped {before - len(merged)} duplicate transcripts from overlap bands")

    adata = quantify_baysor(merged)
    build_spatialdata_object(adata, method, mask=None)
    print(f"wrote data/spatialdata/{method}.zarr: {adata.n_obs} cells x {adata.n_vars} genes, "
          f"{int(adata.X.sum())} assigned transcripts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", required=True, choices=["plain", "prior", "conf", "nuclear_prior"])
    parser.add_argument("--confidence", type=float, default=None, choices=[0.5, 0.8, 1.0])
    parser.add_argument("--nuclear-prior-detector", dest="detector", choices=["stardist", "mesmer"], default=None)
    args = parser.parse_args()
    main(args.variant, args.confidence, args.detector)
