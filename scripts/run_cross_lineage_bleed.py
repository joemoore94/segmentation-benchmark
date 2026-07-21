"""Cross-lineage bleed spatial analysis.

For each segmentation method, identifies cells of one lineage (e.g. T cells)
that aberrantly express markers of a different lineage (e.g. CAF markers),
then maps those cells spatially alongside the "source" cell type to show that
high-bleed cells cluster at lineage boundaries - a signature of segmentation
mis-assignment rather than genuine co-expression.

Reads:  data/processed/roi/adata_*.h5ad
Writes: results/figures/cross_lineage_bleed.png
        results/figures/cross_lineage_bleed_detail.png
        results/tables/cross_lineage_bleed_stats.csv
        results/cache/cross_lineage_bleed_analysis.pkl (see below)

Leiden clustering + cell-type annotation is the slow part of this script and
doesn't depend on anything plot-specific (bleed markers, thresholds, panel
layout), so it's cached to results/cache/cross_lineage_bleed_analysis.pkl
after the first run - see TEST.md's "Expensive analysis scripts" section for
why. Subsequent runs reuse the cache and only redo the (fast) bleed-score /
distance / plotting code, so a pure layout fix (e.g. hiding an empty grid
cell) never re-triggers clustering. Pass --recompute to force a fresh
analysis.

IMPORTANT: Leiden clustering is not exactly reproducible across environment
rebuilds (see TEST.md#known-limitations) - a fresh --recompute run can shift
which cells land in which cell type enough to change the headline numbers
cited in FULL_PROJECT.md/README.md. Don't --recompute and overwrite the
committed cache/outputs without diffing the result against those citations
first.

Each output is also independently regenerable via --figure, so fixing one
figure doesn't require redrawing the other:

    panel | detail | all

Usage::

    conda run -n segan python scripts/run_cross_lineage_bleed.py
    conda run -n segan python scripts/run_cross_lineage_bleed.py --figure panel
    conda run -n segan python scripts/run_cross_lineage_bleed.py --recompute
"""

from __future__ import annotations

import argparse
import pickle
from typing import cast
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.spatial import cKDTree

from segbench.segan.constants import (
    CELLTYPE_COLORS,
    CLUSTER_ANNOTATIONS,
    METHOD_LABELS,
)
from segbench.segan.load import load_method, method_exists
from segbench.segan.style import apply_style
FIGURES = Path("results/figures")
TABLES = Path("results/tables")
CACHE_PATH = Path("results/cache/cross_lineage_bleed_analysis.pkl")

CAF_MARKERS = ["LUM", "SFRP4", "FBLN1", "CCDC80", "THBS2", "MMP2"]
T_CELL_MARKERS = ["CD3E", "CD3G", "TRAC", "TRBC1", "CD96", "IL7R", "CCL5"]

METHODS = [
    ("10x_native",              "adata_10x.h5ad"),
    ("voronoi",                 "adata_voronoi.h5ad"),
    ("voronoi_mesmer",          "adata_voronoi_mesmer.h5ad"),
    ("baysor_prior_c10",        "adata_baysor_prior_c10.h5ad"),
    ("watershed_10x",           "adata_watershed_10x.h5ad"),
    ("cellpose_cyto3_density",  "adata_cellpose_cyto3_density.h5ad"),
    ("mesmer_wholecell_density", "adata_mesmer_wholecell_density.h5ad"),
]

DETAIL_KEY = "voronoi"  # typically highest bleed


def _cluster_and_annotate(adata: ad.AnnData) -> ad.AnnData:
    sc.settings.verbosity = 0
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30, random_state=0)
    sc.pp.neighbors(adata, n_neighbors=15, random_state=0)
    sc.tl.leiden(adata, resolution=1.0, random_state=0, flavor="igraph")
    adata.obs["cell_type"] = (
        adata.obs["leiden"].map(CLUSTER_ANNOTATIONS).astype("category")
    )
    return adata


def _run_expensive_analysis(methods: list[tuple[str, str]]) -> dict:
    """Leiden clustering + cell-type annotation per method (the slow part).

    Returns {method_key: {"cell_type": array, "obs_names": array}} so a
    figure function can cheaply reload the raw adata and reattach these
    labels, without redoing PCA/neighbors/Leiden.
    """
    result: dict[str, dict] = {}
    for key, _fname in methods:
        if not method_exists(key):
            print(f"  {key}: skipped (not found)")
            continue
        label = METHOD_LABELS[key]
        print(f"Clustering {label}...")
        adata = load_method(key)
        adata = _cluster_and_annotate(adata)
        result[key] = {
            "cell_type": adata.obs["cell_type"].to_numpy(),
            "obs_names": adata.obs_names.to_numpy(),
        }
    return result


def _load_annotated(key: str, cached: dict) -> ad.AnnData:
    """Cheaply reload a method's adata and reattach its cached cell_type labels."""
    adata = load_method(key)
    labels = pd.Series(cached[key]["cell_type"], index=cached[key]["obs_names"])
    adata.obs["cell_type"] = labels.reindex(adata.obs_names).astype("category")
    return adata


def _bleed_score(adata: ad.AnnData, markers: list[str]) -> np.ndarray:
    """Mean log-normalized expression of foreign markers per cell."""
    available = [g for g in markers if g in adata.var_names]
    if not available:
        return np.zeros(adata.n_obs)
    X = adata[:, available].X
    if sp.issparse(X):
        X = X.toarray()
    return cast(np.ndarray, np.mean(X, axis=1))


def _nearest_source_dist(
    target_coords: np.ndarray,
    source_coords: np.ndarray,
) -> np.ndarray:
    """Distance from each target cell to its nearest source cell (microns)."""
    if len(source_coords) == 0:
        return np.full(len(target_coords), np.inf)
    tree = cKDTree(source_coords)
    dists, _ = tree.query(target_coords, k=1)
    return cast(np.ndarray, dists)


def fig_bleed_spatial(
    adata: ad.AnnData,
    method_label: str,
    ax: plt.Axes,
    target_type: str = "T cells",
    source_type: str = "CAFs",
    bleed_markers: list[str] = CAF_MARKERS,
) -> dict:
    """Plot one spatial panel: target cells colored by bleed, source cells shown."""
    ct = adata.obs["cell_type"]
    cx = adata.obs["centroid_x"].values
    cy = adata.obs["centroid_y"].values

    target_mask = ct == target_type
    source_mask = ct == source_type
    other_mask = ~target_mask & ~source_mask

    bleed = _bleed_score(adata, bleed_markers)
    target_bleed = bleed[target_mask]

    bleed_thresh = float(np.median(target_bleed))
    high_bleed_mask = target_mask & (bleed > bleed_thresh)

    ax.scatter(
        cx[other_mask & ~source_mask], cy[other_mask & ~source_mask],
        c="#E8E8E8", s=1, alpha=0.1, rasterized=True,
    )
    ax.scatter(
        cx[source_mask], cy[source_mask],
        c=CELLTYPE_COLORS[source_type], s=8, alpha=0.45,
        label=source_type, rasterized=True,
    )

    if high_bleed_mask.any():
        sc = ax.scatter(
            cx[high_bleed_mask], cy[high_bleed_mask],
            c=bleed[high_bleed_mask],
            cmap="YlOrRd", s=18, alpha=0.9, zorder=5,
            vmin=bleed_thresh,
            vmax=np.percentile(bleed[high_bleed_mask], 98),
            edgecolors="black", linewidth=0.4,
            label=f"{target_type} (above-median {source_type} bleed)",
            rasterized=True,
        )
        cbar = plt.colorbar(sc, ax=ax, shrink=0.6, pad=0.02)
        cbar.set_label(f"Mean {source_type} marker expr", fontsize=15)
        cbar.ax.tick_params(labelsize=13)

    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("x (μm)")
    ax.set_ylabel("y (μm)")
    ax.set_title(method_label, fontweight="bold")
    ax.legend(loc="upper right", fontsize=12, markerscale=2)

    # Compute stats
    target_coords = np.column_stack([cx[target_mask], cy[target_mask]])
    source_coords = np.column_stack([cx[source_mask], cy[source_mask]])
    high_coords = np.column_stack([cx[high_bleed_mask], cy[high_bleed_mask]]) if high_bleed_mask.any() else np.empty((0, 2))

    dist_all_target = _nearest_source_dist(target_coords, source_coords)
    dist_high = _nearest_source_dist(high_coords, source_coords) if len(high_coords) > 0 else np.array([])

    return {
        "method": method_label,
        "n_target": int(target_mask.sum()),
        "n_source": int(source_mask.sum()),
        "n_high_bleed": int(high_bleed_mask.sum()),
        "pct_high_bleed": high_bleed_mask.sum() / max(target_mask.sum(), 1) * 100,
        "median_dist_all_target_to_source": float(np.median(dist_all_target)),
        "median_dist_high_bleed_to_source": float(np.median(dist_high)) if len(dist_high) > 0 else float("nan"),
    }


def fig_bleed_detail(
    adata: ad.AnnData,
    method_label: str,
    target_type: str = "T cells",
    source_type: str = "CAFs",
    bleed_markers: list[str] = CAF_MARKERS,
) -> plt.Figure:
    """Detailed single-method figure: spatial map + scatter + histogram."""
    ct = adata.obs["cell_type"]
    cx = adata.obs["centroid_x"].values
    cy = adata.obs["centroid_y"].values

    target_mask = ct == target_type
    source_mask = ct == source_type

    bleed = _bleed_score(adata, bleed_markers)
    target_bleed = bleed[target_mask]

    bleed_thresh = float(np.median(target_bleed))
    high = target_bleed > bleed_thresh
    low = ~high

    target_coords = np.column_stack([cx[target_mask], cy[target_mask]])
    source_coords = np.column_stack([cx[source_mask], cy[source_mask]])
    dist_to_source = _nearest_source_dist(target_coords, source_coords)

    apply_style(scatter=True)
    fig, axes = plt.subplots(1, 3, figsize=(30, 9))

    # Left: spatial map - above-median T cells + CAFs
    other_mask = ~target_mask & ~source_mask
    axes[0].scatter(cx[other_mask], cy[other_mask], c="#E8E8E8", s=1, alpha=0.1, rasterized=True)
    axes[0].scatter(
        cx[source_mask], cy[source_mask],
        c=CELLTYPE_COLORS[source_type], s=8, alpha=0.45,
        label=source_type, rasterized=True,
    )
    high_mask_full = target_mask & (bleed > bleed_thresh)
    sc = axes[0].scatter(
        cx[high_mask_full], cy[high_mask_full],
        c=bleed[high_mask_full], cmap="YlOrRd", s=18, alpha=0.9, zorder=5,
        vmin=bleed_thresh,
        vmax=np.percentile(bleed[high_mask_full], 98) if high_mask_full.any() else 1,
        edgecolors="black", linewidth=0.4, rasterized=True,
    )
    cbar = plt.colorbar(sc, ax=axes[0], shrink=0.6, pad=0.02)
    cbar.set_label(f"Mean {source_type} marker expr", fontsize=14)
    axes[0].set_aspect("equal")
    axes[0].invert_yaxis()
    axes[0].set_xlabel("x (μm)")
    axes[0].set_ylabel("y (μm)")
    axes[0].set_title(f"Above-median {target_type} + {source_type}", fontweight="bold")
    axes[0].legend(loc="upper right", fontsize=11, markerscale=2)

    # Center: bleed score vs. distance to nearest source cell
    axes[1].scatter(
        dist_to_source[low], target_bleed[low],
        c=CELLTYPE_COLORS[target_type], s=6, alpha=0.2,
        label="Below median", rasterized=True,
    )
    axes[1].scatter(
        dist_to_source[high], target_bleed[high],
        c="firebrick", s=12, alpha=0.5,
        label="Above median", rasterized=True,
    )
    axes[1].axhline(bleed_thresh, color="gray", ls="--", lw=1, label=f"Median ({bleed_thresh:.2f})")
    axes[1].set_xlabel(f"Distance to nearest {source_type} (μm)")
    axes[1].set_ylabel(f"Mean {source_type} marker expression")
    axes[1].set_title("Bleed vs. proximity", fontweight="bold")
    axes[1].legend(fontsize=11)

    # Right: distance histograms split by above/below median bleed
    cap = min(200, dist_to_source.max())
    bins = np.linspace(0, cap, 40)
    axes[2].hist(
        dist_to_source[low], bins=bins, alpha=0.5, density=True,
        color=CELLTYPE_COLORS[target_type], label="Below median bleed",
    )
    axes[2].hist(
        dist_to_source[high], bins=bins, alpha=0.5, density=True,
        color="firebrick", label="Above median bleed",
    )
    axes[2].set_xlabel(f"Distance to nearest {source_type} (μm)")
    axes[2].set_ylabel("Density")
    axes[2].set_title(f"{target_type} proximity to {source_type}", fontweight="bold")
    axes[2].legend(fontsize=11)

    fig.suptitle(
        f"Cross-lineage bleed: {target_type} × {source_type} markers - {method_label}",
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return fig


def _fig_panel(cached: dict) -> None:
    """Multi-method comparison panel + stats table."""
    apply_style(scatter=True)
    available = [(key, fname) for key, fname in METHODS if key in cached]
    _n = len(available)
    # 3 columns rather than 4 -- fewer, wider panels read better at the fixed
    # display width a README renders this at, since each panel then claims a
    # bigger share of that width instead of a quarter of it.
    _ncols = min(_n, 3)
    _nrows = (_n + _ncols - 1) // _ncols
    fig, axes = plt.subplots(_nrows, _ncols, figsize=(8.5 * _ncols, 7.5 * _nrows))
    axes = axes.ravel()

    stats_rows = []
    for i, (key, _fname) in enumerate(available):
        label = METHOD_LABELS[key]
        print(f"Plotting {label}...")
        adata = _load_annotated(key, cached)
        stats = fig_bleed_spatial(adata, label, axes[i])
        stats_rows.append(stats)
        print(f"  {stats['n_target']} T cells, {stats['n_high_bleed']} with high CAF bleed "
              f"({stats['pct_high_bleed']:.1f}%)")
        print(f"  Median dist to CAF: all T cells={stats['median_dist_all_target_to_source']:.1f} μm, "
              f"high-bleed={stats['median_dist_high_bleed_to_source']:.1f} μm")

    for j in range(len(available), _nrows * _ncols):
        axes[j].axis("off")

    fig.suptitle(
        "T cells expressing CAF markers: spatial distribution across methods",
        fontweight="bold", fontsize=26,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIGURES / "cross_lineage_bleed.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved {FIGURES / 'cross_lineage_bleed.png'}")

    stats_df = pd.DataFrame(stats_rows)
    stats_df.to_csv(TABLES / "cross_lineage_bleed_stats.csv", index=False)
    print(f"Saved {TABLES / 'cross_lineage_bleed_stats.csv'}")

    print("\n=== Summary ===")
    print(stats_df.to_string(index=False))


def _fig_detail(cached: dict) -> None:
    """Detailed single-method figure (Voronoi CP - typically highest bleed)."""
    if DETAIL_KEY not in cached:
        print(f"  {DETAIL_KEY}: skipped (not found)")
        return
    apply_style(scatter=True)
    print(f"\nGenerating detail figure for {METHOD_LABELS[DETAIL_KEY]}...")
    adata = _load_annotated(DETAIL_KEY, cached)
    fig_detail = fig_bleed_detail(adata, METHOD_LABELS[DETAIL_KEY])
    fig_detail.savefig(
        FIGURES / "cross_lineage_bleed_detail.png",
        dpi=200, bbox_inches="tight",
    )
    plt.close(fig_detail)
    print(f"Saved {FIGURES / 'cross_lineage_bleed_detail.png'}")


FIGURE_FUNCS = {
    "panel": _fig_panel,
    "detail": _fig_detail,
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--recompute", action="store_true",
        help="Ignore results/cache/cross_lineage_bleed_analysis.pkl and redo "
             "Leiden clustering instead of reusing the cache. Leiden is not "
             "exactly reproducible across environment rebuilds (see "
             "TEST.md#known-limitations) -- diff the result against "
             "FULL_PROJECT.md/README.md before committing it.",
    )
    parser.add_argument(
        "--figure", nargs="+", choices=[*FIGURE_FUNCS, "all"], default=["all"],
        help="Which output(s) to (re)generate. Default: all. 'panel' only "
             "touches cross_lineage_bleed.png + the stats csv; 'detail' only "
             "touches cross_lineage_bleed_detail.png.",
    )
    args = parser.parse_args()

    FIGURES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)

    if CACHE_PATH.exists() and not args.recompute:
        print(f"Loading cached analysis from {CACHE_PATH} (pass --recompute to redo it)...")
        with open(CACHE_PATH, "rb") as f:
            cached = pickle.load(f)
    else:
        cached = _run_expensive_analysis(METHODS)
        CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(CACHE_PATH, "wb") as f:
            pickle.dump(cached, f)
        print(f"\nCached analysis to {CACHE_PATH}")

    selected = list(FIGURE_FUNCS) if "all" in args.figure else args.figure
    for name in selected:
        FIGURE_FUNCS[name](cached)

    print("\nDone.")


if __name__ == "__main__":
    main()
