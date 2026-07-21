"""Extract the benchmark ROI from the raw Xenium bundle.

Thin CLI wrapper around segimg.io.extract_roi(), plus roi_metadata.json so
downstream stages (segcore, segan) can read the ROI bounds/pixel
size/transcript count instead of hardcoding them as duplicated Python
literals.

Reads:  data/raw/ (the downloaded Xenium bundle)
Writes: data/processed/roi/{dapi,he}.tif, transcripts.parquet, cells.parquet,
        {cell,nucleus}_boundaries.parquet, cell_feature_matrix.h5ad,
        roi_metadata.json

Usage::

    conda run -n segimg python scripts/extract_roi.py
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from segbench.segimg.io import PIXEL_SIZE, extract_roi

RAW_DIR = Path("data/raw")
OUT_DIR = Path("data/processed/roi")

# 2mm x 2mm ROI in the Xenium "global" coordinate system (microns). Chosen by
# a tissue-coverage-balanced grid search over marker density (see
# docs/dataset.md "ROI selection" for the full method) - not (0,0)-origin,
# the raw slide spans roughly x=[3, 10291], y=[6, 11432] um.
XMIN, YMIN, XMAX, YMAX = 5600.0, 8000.0, 7600.0, 10000.0


def main() -> None:
    extract_roi(RAW_DIR, OUT_DIR, XMIN, YMIN, XMAX, YMAX, pixel_size=PIXEL_SIZE)

    n_transcripts = len(pd.read_parquet(OUT_DIR / "transcripts.parquet"))
    metadata = {
        "pixel_size": PIXEL_SIZE,
        "xmin": XMIN, "ymin": YMIN, "xmax": XMAX, "ymax": YMAX,
        "total_transcripts": n_transcripts,
    }
    with open(OUT_DIR / "roi_metadata.json", "w") as f:
        json.dump(metadata, f, indent=2)
    print(f"ROI extracted: {n_transcripts} transcripts -> {OUT_DIR}")
    print(f"roi_metadata.json: {metadata}")


if __name__ == "__main__":
    main()
