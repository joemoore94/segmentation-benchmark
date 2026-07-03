"""Load a segmentation method's quantified table from spatial-segmentation-core's output.

Replaces every script's previous ``ad.read_h5ad(ROI_DIR / f"adata_{m}.h5ad")``
call. ``sdata.tables["table"]`` is a plain AnnData, so nothing downstream
(compare.py, spatial.py, or any analysis script) needs to change beyond this
one read call.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import spatialdata

SPATIALDATA_DIR = Path("data/spatialdata")


def load_method(name: str) -> ad.AnnData:
    """Return the per-cell AnnData table for segmentation method ``name``."""
    sdata = spatialdata.read_zarr(str(SPATIALDATA_DIR / f"{name}.zarr"))
    return sdata.tables["table"]


def method_exists(name: str) -> bool:
    """Whether ``data/spatialdata/<name>.zarr`` exists.

    Replaces every script's previous ``(ROI_DIR / f"adata_{m}.h5ad").exists()``
    check — some methods (late additions, one-off candidates) are optional
    and scripts skip them when not present.
    """
    return (SPATIALDATA_DIR / f"{name}.zarr").exists()
