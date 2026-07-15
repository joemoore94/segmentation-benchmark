"""Voronoi assignment: every transcript to its nearest nuclear centroid.

Unlike the geometric/watershed expansions, Voronoi never touches a pixel
mask -- it's pure nearest-centroid assignment (scipy cKDTree) on a
detector's already-quantified centroids, so it belongs entirely here, not
split with segimg. Reads a detector's own SpatialData
object (built by quantify_nuclear_masks.py) for its centroids/cell ids.

Also builds the 10x Ranger variant, which the original build_expanded_adatas.py
didn't cover (adata_voronoi_10x_ranger.h5ad existed on disk with no committed
script producing it -- the same gap closed elsewhere for the 10x Ranger mask
itself).

Usage::

    conda run -n segcore python scripts/build_voronoi_spatialdata.py --detector cellpose
    conda run -n segcore python scripts/build_voronoi_spatialdata.py --detector mesmer
    conda run -n segcore python scripts/build_voronoi_spatialdata.py --detector stardist
    conda run -n segcore python scripts/build_voronoi_spatialdata.py --detector 10x_ranger
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import spatialdata
from scipy.spatial import cKDTree

from segbench.segcore.build import build_spatialdata_object

ROI_DIR = Path("data/processed/roi")
SPATIALDATA_DIR = Path("data/spatialdata")

METHOD_KEY = {
    "cellpose": "voronoi",
    "mesmer": "voronoi_mesmer",
    "stardist": "voronoi_stardist",
    "10x_ranger": "voronoi_10x_ranger",
}


def build_voronoi(adata_seed: ad.AnnData, transcripts: pd.DataFrame) -> ad.AnnData:
    centroids = adata_seed.obs[["centroid_x", "centroid_y"]].to_numpy()
    cell_ids = adata_seed.obs_names.to_numpy()

    xy_tx = transcripts[["x_location", "y_location"]].to_numpy()
    tree = cKDTree(centroids)
    _, idx = tree.query(xy_tx, workers=-1)

    tx = transcripts.copy()
    tx["cell_id"] = cell_ids[idx]

    counts = (
        tx.groupby(["cell_id", "feature_name"])
        .size()
        .unstack(fill_value=0)
    )

    obs_cols = [c for c in ["centroid_x", "centroid_y", "area"] if c in adata_seed.obs]
    obs = adata_seed.obs[obs_cols].copy()
    obs = obs.reindex(counts.index)
    obs.index = obs.index.astype(str)
    counts.index = counts.index.astype(str)

    return ad.AnnData(
        X=counts.to_numpy(dtype=np.float32),
        obs=obs,
        var=pd.DataFrame(index=counts.columns.astype(str)),
    )


def main(detector: str) -> None:
    transcripts = pd.read_parquet(ROI_DIR / "transcripts_baysor.parquet")
    seed_sdata = spatialdata.read_zarr(str(SPATIALDATA_DIR / f"{detector}.zarr"))
    adata_seed = seed_sdata.tables["table"]

    adata_vor = build_voronoi(adata_seed, transcripts)
    method = METHOD_KEY[detector]
    build_spatialdata_object(adata_vor, method, mask=None)

    n_tx = int(adata_vor.X.sum())
    print(f"{method}: {adata_vor.n_obs} cells, {n_tx} transcripts "
          f"({n_tx / len(transcripts):.1%} capture) -> data/spatialdata/{method}.zarr")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--detector", required=True, choices=list(METHOD_KEY))
    args = parser.parse_args()
    main(args.detector)
