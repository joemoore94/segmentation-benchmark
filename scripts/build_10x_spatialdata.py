"""Build a SpatialData object for 10x's native (Xenium Ranger) cell segmentation.

10x's own segmentation is already computed -- nothing to run here. This just
merges its quantified cell x gene matrix (``cell_feature_matrix.h5ad``) with
per-cell spatial metadata (``cells.parquet``) into the same ``obs`` schema
(``centroid_x``/``centroid_y``/``n_transcripts``) used by the other methods,
so it can be compared via segan's compare.py.

Usage::

    conda run -n segcore python scripts/build_10x_spatialdata.py
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import pandas as pd

from segbench.segcore.build import build_spatialdata_object

ROI_DIR = Path("data/processed/roi")


def main() -> None:
    adata = ad.read_h5ad(ROI_DIR / "cell_feature_matrix.h5ad")

    cells = pd.read_parquet(ROI_DIR / "cells.parquet")
    cells["cell_id"] = cells["cell_id"].apply(lambda b: b.decode())
    cells = cells.set_index("cell_id").reindex(adata.obs_names)

    adata.obs["centroid_x"] = cells["x_centroid"].to_numpy()
    adata.obs["centroid_y"] = cells["y_centroid"].to_numpy()
    adata.obs["n_transcripts"] = cells["transcript_counts"].to_numpy()
    # Already in um^2 (unlike CellPose's `area`, which is in px^2) -- kept
    # under distinct names so they don't get picked up by compare.size_summary's
    # `area`/`n_transcripts` branch and mixed with CellPose's pixel areas.
    adata.obs["nucleus_area_um2"] = cells["nucleus_area"].to_numpy()
    adata.obs["cell_area_um2"] = cells["cell_area"].to_numpy()

    build_spatialdata_object(adata, "10x_native", mask=None)
    print(f"wrote data/spatialdata/10x_native.zarr: {adata.n_obs} cells x {adata.n_vars} genes")


if __name__ == "__main__":
    main()
