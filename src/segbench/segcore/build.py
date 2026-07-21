"""Wrap a quantified AnnData (+ optional label mask) into a SpatialData object.

Schema: ``.tables["table"]`` always; ``.labels[...]`` only for mask-based
methods (Baysor/Voronoi/10x-native have no pixel mask). No
``.images``/``.points``/``.shapes`` per method - DAPI, H&E, and transcripts
stay once as plain files in the shared data/processed/roi/, not duplicated
into 33 zarr stores. Every function in segan's
compare.py/spatial.py consumes only adata.X/.obs/.var_names, so
``.tables["table"]`` (a plain AnnData) is all that layer ever needs.

API verified against the installed spatialdata==0.7.3: TableModel.parse's
region/region_key/instance_key linkage and the region-less standalone-table
path both round-trip through write()/read_zarr() with bit-identical
obs/X/var_names.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import spatialdata
from numpy.typing import NDArray
from spatialdata.models import Labels2DModel, TableModel

SPATIALDATA_DIR = Path("data/spatialdata")


def build_spatialdata_object(
    adata: ad.AnnData,
    method: str,
    mask: NDArray[np.integer] | None = None,
) -> spatialdata.SpatialData:
    """Wrap ``adata`` (output of quantify_cells/quantify_baysor) for ``method``.

    Writes ``data/spatialdata/<method>.zarr`` and returns the SpatialData
    object. ``mask`` is the label image the AnnData was quantified from, or
    ``None`` for transcript-level methods (Baysor, Voronoi, 10x native)
    that have no pixel mask.
    """
    adata = adata.copy()
    adata.obsm["spatial"] = adata.obs[["centroid_x", "centroid_y"]].to_numpy()

    elements: dict = {}
    if mask is not None:
        labels_key = f"{method}_labels"
        elements["labels"] = {labels_key: Labels2DModel.parse(mask, dims=("y", "x"))}
        adata.obs["region"] = labels_key
        adata.obs["instance_id"] = adata.obs_names.astype(int)
        table = TableModel.parse(
            adata, region=labels_key, region_key="region", instance_key="instance_id"
        )
    else:
        table = TableModel.parse(adata)

    sdata = spatialdata.SpatialData(tables={"table": table}, **elements)

    SPATIALDATA_DIR.mkdir(parents=True, exist_ok=True)
    out_path = SPATIALDATA_DIR / f"{method}.zarr"
    sdata.write(str(out_path), overwrite=True)
    return sdata
