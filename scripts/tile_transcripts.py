"""Split a transcript table into 4 overlapping quadrant tiles for Baysor.

Baysor's main-EM runtime scales roughly as N^1.8 with transcript count
(docs/dataset.md), so the full 2mm x 2mm ROI (3.39M transcripts) is run as 4
separate ~1mm x 1mm quadrants instead of one job. Each quadrant is padded by
``MARGIN`` on its interior edges so Baysor sees full local context near tile
boundaries; segcore's build_baysor_spatialdata.py later
keeps only cells whose centroid falls in each tile's non-padded "core"
region, so the padding is discarded rather than double-counted.

Coordinates are left in the original ROI-global frame (no re-origin): Baysor's
``scale``/``scale_std`` are physical and origin-independent, and keeping global
coords means the merged output's centroids are directly usable for
``match_cells_by_centroid`` against the other (full-ROI) methods.

Three variants (consolidates what were three near-identical scripts):
  plain          transcripts_baysor.csv          -> baysor_tiles/
  prior          transcripts_baysor_prior.csv     -> baysor_prior_tiles/
  nuclear_prior  transcripts_baysor_<method>_prior.csv -> baysor_<method>_prior_c10_tiles/
                 (requires --method {stardist,mesmer})

Usage::

    conda run -n segimg python scripts/tile_transcripts.py --variant plain
    conda run -n segimg python scripts/tile_transcripts.py --variant prior
    conda run -n segimg python scripts/tile_transcripts.py --variant nuclear_prior --method stardist
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from segbench.segimg.io import ROI_DIR

ROI_EXTENT = (0.0, 2000.0)  # microns, both x and y
MARGIN = 50.0  # microns of padding on each interior tile edge

TILES = {
    "x0_y0": ((0.0, 1000.0), (0.0, 1000.0)),
    "x1_y0": ((1000.0, 2000.0), (0.0, 1000.0)),
    "x0_y1": ((0.0, 1000.0), (1000.0, 2000.0)),
    "x1_y1": ((1000.0, 2000.0), (1000.0, 2000.0)),
}


def _pad(bounds: tuple[float, float]) -> tuple[float, float]:
    lo, hi = bounds
    return (max(ROI_EXTENT[0], lo - MARGIN), min(ROI_EXTENT[1], hi + MARGIN))


def _io_paths(variant: str, method: str | None) -> tuple[Path, Path]:
    if variant == "plain":
        return ROI_DIR / "transcripts_baysor.csv", ROI_DIR / "baysor_tiles"
    if variant == "prior":
        return ROI_DIR / "transcripts_baysor_prior.csv", ROI_DIR / "baysor_prior_tiles"
    if variant == "nuclear_prior":
        if method is None:
            raise ValueError("--method is required for --variant nuclear_prior")
        return (
            ROI_DIR / f"transcripts_baysor_{method}_prior.csv",
            ROI_DIR / f"baysor_{method}_prior_c10_tiles",
        )
    raise ValueError(f"unknown variant: {variant}")


def main(variant: str, method: str | None) -> None:
    in_path, out_dir = _io_paths(variant, method)
    out_dir.mkdir(parents=True, exist_ok=True)

    transcripts = pd.read_csv(in_path)
    print(f"loaded {len(transcripts)} transcripts from {in_path.name}")

    manifest = {}
    for name, (x_core, y_core) in TILES.items():
        x_pad, y_pad = _pad(x_core), _pad(y_core)
        mask = (
            transcripts["x_location"].between(*x_pad)
            & transcripts["y_location"].between(*y_pad)
        )
        tile = transcripts.loc[mask]
        out_path = out_dir / f"transcripts_{name}.csv"
        tile.to_csv(out_path, index=False)
        manifest[name] = {
            "core_x": x_core,
            "core_y": y_core,
            "padded_x": x_pad,
            "padded_y": y_pad,
            "n_transcripts": len(tile),
        }
        print(f"{name}: core x={x_core} y={y_core}, padded x={x_pad} y={y_pad}, "
              f"{len(tile)} transcripts -> {out_path}")

    with open(out_dir / "manifest.json", "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"manifest -> {out_dir / 'manifest.json'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", required=True, choices=["plain", "prior", "nuclear_prior"])
    parser.add_argument("--method", choices=["stardist", "mesmer"], default=None)
    args = parser.parse_args()
    main(args.variant, args.method)
