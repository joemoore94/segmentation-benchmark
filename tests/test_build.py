from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import spatialdata

from segbench.segcore.build import build_spatialdata_object


def test_masked_method_round_trips_through_zarr(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)

    mask = np.zeros((20, 20), dtype=np.int32)
    mask[2:5, 2:5] = 1
    mask[10:14, 10:14] = 2
    obs = pd.DataFrame(
        {"centroid_x": [3.0, 12.0], "centroid_y": [3.0, 12.0], "area": [9.0, 16.0]},
        index=["1", "2"],
    )
    X = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32)
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=["GENE1", "GENE2"]))

    build_spatialdata_object(adata, "test_method", mask=mask)

    sdata = spatialdata.read_zarr(str(tmp_path / "data" / "spatialdata" / "test_method.zarr"))
    table = sdata.tables["table"]
    assert list(table.obs_names) == list(adata.obs_names)
    assert np.array_equal(np.asarray(table.X), np.asarray(adata.X))
    assert np.array_equal(
        table.obs["centroid_x"].to_numpy(), adata.obs["centroid_x"].to_numpy()
    )
    assert "test_method_labels" in sdata.labels
    assert np.array_equal(np.asarray(sdata.labels["test_method_labels"].data), mask)


def test_maskless_method_round_trips_through_zarr(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)

    obs = pd.DataFrame(
        {"centroid_x": [3.0, 12.0], "centroid_y": [3.0, 12.0], "n_transcripts": [5, 9]},
        index=["c1", "c2"],
    )
    X = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32)
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=["GENE1", "GENE2"]))

    build_spatialdata_object(adata, "baysor_test", mask=None)

    sdata = spatialdata.read_zarr(str(tmp_path / "data" / "spatialdata" / "baysor_test.zarr"))
    table = sdata.tables["table"]
    assert list(table.obs_names) == list(adata.obs_names)
    assert np.array_equal(np.asarray(table.X), np.asarray(adata.X))
    assert len(sdata.labels) == 0
