"""Cluster 3 spatial validation: contamination-marker reproduction + CAF-proximity test.

Cluster 3 (NNMT/LUM/POSTN-high luminal epithelial subcluster) was flagged in
the resolution-sensitivity analysis as either genuine EMT or segmentation
contamination. FULL_PROJECT.md cites a matched-cell stromal/luminal
marker-ratio table (cluster3_stromal_test.csv) testing that, but no script
producing it was ever checked in, and it predates the 3 methods later
promoted to the full Stages 7-16 waterfall. This script reproduces that
table from scratch across all 11 methods, and adds a genuine spatial
neighborhood test: are Cluster 3 cells closer to CAFs than a null built from
other (non-Cluster-3) luminal epithelial cells?

Identifying "Cluster 3": Leiden cluster *numbering* is not stable across
scanpy/igraph/leidenalg versions even at a fixed seed (see
TEST.md#known-limitations) -- confirmed directly while building this script:
looking up a literal historical cluster ID resolves to a different cell type
in this environment. So this clusters the whole 10x-native dataset, uses
score_and_assign (marker-score based, ID-independent) to find which Leiden
clusters are majority "Luminal epithelial", and picks the one with the
highest combined NNMT+LUM+POSTN mean expression -- that reproduces the
documented population regardless of what its Leiden ID happens to be this
run.

Reads:  data/spatialdata/*.zarr (via segan.load)
Writes: results/tables/cluster3_stromal_test.csv
        results/tables/cluster3_caf_proximity.csv
        results/figures/cluster3_stromal_ratio.png
        results/figures/cluster3_caf_proximity.png

Usage::

    conda run -n segan python scripts/run_cluster3_spatial.py
"""

from __future__ import annotations

from pathlib import Path
from typing import cast

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

from segbench.segan.compare import cluster_cell_types, score_and_assign
from segbench.segan.constants import METHOD_COLORS, METHOD_LABELS
from segbench.segan.load import load_method, method_exists
from segbench.segan.spatial import proximity_permutation_test
from segbench.segan.style import apply_style

FIGURES = Path("results/figures")
TABLES = Path("results/tables")

STROMAL_MARKERS = ["LUM", "POSTN", "NNMT"]
LUMINAL_MARKERS = ["GATA3", "ESR1", "PGR"]
MAX_MATCH_DIST = 15.0  # microns -- same radius used throughout this codebase
N_BOOT = 999
RNG_SEED = 0

# Original 8 methods from FULL_PROJECT.md's cluster3_stromal_test.csv, plus
# the 3 methods promoted to the full Stages 7-16 waterfall after that table
# was written (it explicitly notes they're missing).
METHODS = [
    ("10x_native", "10x native"),
    ("voronoi", "Voronoi (CP)"),
    ("voronoi_stardist", "Voronoi (SD)"),
    ("voronoi_mesmer", "Voronoi (M)"),
    ("voronoi_10x_ranger", "Voronoi (10x)"),
    ("baysor", "Baysor"),
    ("baysor_prior_c10", "Baysor (CP prior 1.0)"),
    ("baysor_mesmer_prior_c10", "Baysor (M prior 1.0)"),
    ("watershed_10x", "Watershed (10x)"),
    ("cellpose_cyto3_density", "Cellpose cyto3 (DAPI+density)"),
    ("mesmer_wholecell_density", "Mesmer WC (DAPI+density)"),
]

# Same roster run_cross_lineage_bleed.py covers for its CAF-proximity-style
# analysis -- duplicated (not imported) since scripts in this repo are
# independently runnable; it's a short list of keys.
SPATIAL_METHODS = {
    "10x_native", "voronoi", "voronoi_mesmer", "baysor_prior_c10",
    "watershed_10x", "cellpose_cyto3_density", "mesmer_wholecell_density",
}


def _gene_means(adata: ad.AnnData, genes: list[str]) -> dict[str, float]:
    available = [g for g in genes if g in adata.var_names]
    means: dict[str, float] = {}
    if available and adata.n_obs:
        X = adata[:, available].X
        if sp.issparse(X):
            X = X.toarray()
        means = dict(zip(available, np.asarray(X).mean(axis=0)))
    for g in genes:
        means.setdefault(g, 0.0)
    return means


def identify_cluster3(ref: ad.AnnData) -> tuple[np.ndarray, pd.DataFrame]:
    """Boolean mask of 10x native's Cluster 3 cells, plus a diagnostic table.

    See module docstring for why this doesn't look up a literal Leiden ID.
    """
    leiden = cluster_cell_types(ref)
    cell_type = score_and_assign(ref, set(ref.var_names))

    rows = []
    for cl in sorted(leiden.cat.categories, key=int):
        mask = (leiden == cl).to_numpy()
        majority_luminal = (cell_type[mask] == "Luminal epithelial").mean()
        if majority_luminal <= 0.5:
            continue
        means = _gene_means(ref[mask], STROMAL_MARKERS)
        rows.append({
            "leiden": cl,
            "n_cells": int(mask.sum()),
            "pct_luminal_epithelial": round(majority_luminal * 100, 1),
            **means,
            "stromal_sum": sum(means.values()),
        })
    diag = pd.DataFrame(rows).sort_values("stromal_sum", ascending=False).reset_index(drop=True)
    if diag.empty:
        raise RuntimeError("No Leiden cluster is majority Luminal epithelial -- check score_and_assign output")
    cluster3_id = diag.iloc[0]["leiden"]
    return (leiden == cluster3_id).to_numpy(), diag


def match_cells(
    target_xy: np.ndarray, adata_m: ad.AnnData, max_dist: float = MAX_MATCH_DIST,
) -> np.ndarray:
    """Index into ``adata_m`` of the nearest cell to each ``target_xy`` point,
    or -1 where nothing is within ``max_dist`` microns."""
    xy_m = adata_m.obs[["centroid_x", "centroid_y"]].to_numpy()
    dist, idx = cKDTree(xy_m).query(target_xy)
    idx = idx.copy()
    idx[dist >= max_dist] = -1
    return cast(np.ndarray, idx)


def build_stromal_table(
    cluster3_xy: np.ndarray,
    cluster3_ref_cells: ad.AnnData,
    adatas: dict[str, ad.AnnData],
    matched_idx: dict[str, np.ndarray],
) -> pd.DataFrame:
    rows = []
    for key, _label in METHODS:
        if key not in adatas:
            continue
        if key == "10x_native":
            sub, n_matched = cluster3_ref_cells, cluster3_ref_cells.n_obs
        else:
            idx = matched_idx[key]
            keep = idx >= 0
            sub, n_matched = adatas[key][idx[keep]], int(keep.sum())
        stromal = _gene_means(sub, STROMAL_MARKERS)
        luminal = _gene_means(sub, LUMINAL_MARKERS)
        s_sum, l_sum = sum(stromal.values()), sum(luminal.values())
        rows.append({
            "method": METHOD_LABELS[key],
            "method_key": key,
            "n_matched": n_matched,
            **{f"stromal_{g}": v for g, v in stromal.items()},
            **{f"luminal_{g}": v for g, v in luminal.items()},
            "stromal_luminal_ratio": s_sum / l_sum if l_sum else float("nan"),
        })
    return pd.DataFrame(rows)


def caf_proximity_for_method(
    key: str, adata_m: ad.AnnData, matched_idx_m: np.ndarray,
) -> dict:
    ct = score_and_assign(adata_m, set(adata_m.var_names))
    xy = adata_m.obs[["centroid_x", "centroid_y"]].to_numpy()

    keep = matched_idx_m >= 0
    c3_idx = matched_idx_m[keep]
    c3_xy = xy[c3_idx]

    is_c3 = np.zeros(adata_m.n_obs, dtype=bool)
    is_c3[c3_idx] = True
    caf_xy = xy[(ct == "CAFs").to_numpy()]
    lum_pool_xy = xy[(ct == "Luminal epithelial").to_numpy() & ~is_c3]

    result = proximity_permutation_test(
        c3_xy, caf_xy, lum_pool_xy, n_boot=N_BOOT, seed=RNG_SEED,
    )
    result.update({
        "method": METHOD_LABELS[key],
        "method_key": key,
        "n_cluster3_matched": int(keep.sum()),
    })
    return result


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    apply_style()

    print("Loading 10x native and identifying Cluster 3...")
    ref = load_method("10x_native")
    cluster3_mask, diag = identify_cluster3(ref)
    print(diag.to_string(index=False))
    print(f"\nSelected Cluster 3: {cluster3_mask.sum()} cells "
          f"(leiden id {diag.iloc[0]['leiden']!r}, "
          f"stromal sum {diag.iloc[0]['stromal_sum']:.3f} vs. runner-up "
          f"{diag.iloc[1]['stromal_sum']:.3f})" if len(diag) > 1 else "")

    cluster3_ref_cells = ref[cluster3_mask].copy()
    cluster3_xy = cluster3_ref_cells.obs[["centroid_x", "centroid_y"]].to_numpy()

    print("\nLoading methods and matching Cluster 3 cells by nearest centroid...")
    adatas: dict[str, ad.AnnData] = {"10x_native": ref}
    matched_idx: dict[str, np.ndarray] = {}
    for key, label in METHODS:
        if key == "10x_native":
            continue
        if not method_exists(key):
            print(f"  {label}: skipped (not found)")
            continue
        adatas[key] = load_method(key)
        matched_idx[key] = match_cells(cluster3_xy, adatas[key])
        n_matched = int((matched_idx[key] >= 0).sum())
        print(f"  {label}: {n_matched} / {len(cluster3_xy)} Cluster 3 cells matched")

    print("\nBuilding stromal/luminal ratio table...")
    stromal_df = build_stromal_table(cluster3_xy, cluster3_ref_cells, adatas, matched_idx)
    stromal_df.to_csv(TABLES / "cluster3_stromal_test.csv", index=False)
    print(stromal_df[["method", "n_matched", "stromal_luminal_ratio"]].to_string(index=False))
    print(f"Saved {TABLES / 'cluster3_stromal_test.csv'}")

    print("\nRunning CAF-proximity permutation test...")
    proximity_rows = []
    for key, label in METHODS:
        if key not in adatas or key not in SPATIAL_METHODS:
            continue
        if key == "10x_native":
            idx_m = np.arange(len(cluster3_xy))
        else:
            idx_m = matched_idx[key]
        result = caf_proximity_for_method(key, adatas[key], idx_m)
        proximity_rows.append(result)
        print(f"  {label}: observed={result['median_dist_observed']:.2f}µm, "
              f"null_mean={result['median_dist_null_mean']:.2f}µm, "
              f"p={result['p_value']:.4f}")

    proximity_df = pd.DataFrame(proximity_rows)
    proximity_df.to_csv(TABLES / "cluster3_caf_proximity.csv", index=False)
    print(f"Saved {TABLES / 'cluster3_caf_proximity.csv'}")

    # ---------------------------------------------------------------- figures
    fig, ax = plt.subplots(figsize=(10, 6))
    order = stromal_df.sort_values("stromal_luminal_ratio", ascending=True)
    colors = [METHOD_COLORS.get(k, "#999999") for k in order["method_key"]]
    promoted = {"watershed_10x", "cellpose_cyto3_density", "mesmer_wholecell_density"}
    edge_colors = ["black" if k in promoted else "none" for k in order["method_key"]]
    ax.barh(range(len(order)), order["stromal_luminal_ratio"], color=colors,
            edgecolor=edge_colors, linewidth=2)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order["method"])
    ax.set_xlabel("Stromal / luminal marker ratio (LUM+POSTN+NNMT vs. GATA3+ESR1+PGR)")
    ax.set_title(
        "Cluster 3 stromal contamination by method\n"
        "(black outline = method promoted after the original table was written)",
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(FIGURES / "cluster3_stromal_ratio.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIGURES / 'cluster3_stromal_ratio.png'}")

    fig, ax = plt.subplots(figsize=(10, 6))
    order_p = proximity_df.sort_values("median_dist_observed", ascending=True)
    y = np.arange(len(order_p))
    ax.errorbar(
        order_p["median_dist_null_mean"], y,
        xerr=[
            order_p["median_dist_null_mean"] - order_p["median_dist_null_p05"],
            order_p["median_dist_null_p95"] - order_p["median_dist_null_mean"],
        ],
        fmt="o", color="#999999", label="Null (non-Cluster-3 luminal epithelial)",
        capsize=4,
    )
    ax.scatter(
        order_p["median_dist_observed"], y,
        color=[METHOD_COLORS.get(k, "#333333") for k in order_p["method_key"]],
        s=100, zorder=5, edgecolors="black", linewidth=1, label="Cluster 3 (observed)",
    )
    for yi, (_, row) in zip(y, order_p.iterrows()):
        ax.annotate(f"p={row['p_value']:.3f}",
                    (row["median_dist_observed"], yi),
                    textcoords="offset points", xytext=(8, -4), fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(order_p["method"])
    ax.set_xlabel("Median distance to nearest CAF (µm)")
    ax.set_title(
        "Are Cluster 3 cells closer to CAFs than generic luminal epithelial cells?",
        fontweight="bold",
    )
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9, borderaxespad=0)
    fig.tight_layout()
    fig.savefig(FIGURES / "cluster3_caf_proximity.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIGURES / 'cluster3_caf_proximity.png'}")

    print("\nDone.")


if __name__ == "__main__":
    main()
