"""Reference transcriptome projection.

Fits PCA on companion scRNA-seq (GSE243275 3' sample) subsetted to the
380-gene Xenium panel, projects each segmentation method's cells into that
shared reference space, then clusters in that space and compares results.

Analysis levels:
  1. Cell-by-cell projection + density comparison vs reference
  2. Leiden clustering in reference PCA space (shared embedding across methods)
  3. ARI between reference-space clusterings across methods
  4. Spatial validation: reference-space cluster labels mapped back to tissue

Reads:  reference_data/scrna_3p_filtered_feature_bc_matrix.h5
        data/processed/roi/adata_*.h5ad
Writes: results/figures/ref_projection_umap.png
        results/figures/ref_projection_density.png
        results/figures/ref_projection_ref_clustering.png
        results/figures/ref_projection_spatial.png
        results/figures/ref_projection_ari.png
        results/cache/ref_projection_analysis.pkl (see below)

The PCA fit, per-method Leiden clustering, and UMAP fit/transform are the
slow part of this script (multiple minutes) and don't depend on anything
plot-specific, so their outputs are cached to
results/cache/ref_projection_analysis.pkl after the first run. Subsequent
runs reuse the cache and only redo the (fast) plotting code, so tweaking a
figure's labels/layout takes seconds instead of minutes. Pass --recompute
to force a fresh analysis (e.g. after changing an input adata or N_PCS).

Each output is also independently regenerable via --figure, so fixing one
figure doesn't require redrawing (or recomputing) the other five:

    umap | density | ref_clustering | ari | spatial | displacement | summary

--space tx skips the PCA fit/transform entirely and compares methods
directly in the ~380-dim normalized shared-transcript space instead --
the "same tx sub-manifold" for both datasets, with no linear compression
step in between. Every output gets a "_tx" suffix and its own cache file
(results/cache/ref_projection_analysis_tx.pkl), so it never touches the
default pca-mode outputs cited in FULL_PROJECT.md.

Usage::

    conda run -n segan python scripts/run_reference_projection.py
    conda run -n segan python scripts/run_reference_projection.py --recompute
    conda run -n segan python scripts/run_reference_projection.py --figure displacement
    conda run -n segan python scripts/run_reference_projection.py --space tx
"""

from __future__ import annotations

import argparse
import pickle
from pathlib import Path
from typing import cast

import anndata as ad
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
from matplotlib.collections import PolyCollection
import pandas as pd
import scanpy as sc
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score

from segbench.segan.constants import (
    CLUSTER_ANNOTATIONS,
    METHOD_COLORS as _MC,
    METHOD_LABELS as _ML,
    NUCLEAR_ONLY,
)
from segbench.segan.compare import cluster_cell_types, normalize_log
from segbench.segan.load import load_method, method_exists
from segbench.segan.spatial import density_grid
from segbench.segan.style import apply_style
REF_PATH = Path("reference_data/scrna_3p_filtered_feature_bc_matrix.h5")
FIGURES = Path("results/figures")
TABLES_DIR = Path("results/tables")
CACHE_PATH = Path("results/cache/ref_projection_analysis.pkl")

# key → (file stem, display label)
# 10x native is adata_10x.h5ad (not adata_10x_native.h5ad).
# All methods go through scRNA-seq scoring; 10x native is scored as a method
# alongside every other segmentation so it can be compared on Benchmark 3.
EXPANSION_METHODS = [
    ("10x",                         "10x native"),
    ("voronoi",                     "Voronoi (CP)"),
    ("voronoi_stardist",            "Voronoi (SD)"),
    ("voronoi_mesmer",              "Voronoi (M)"),
    ("voronoi_10x_ranger",          "Voronoi (10x)"),
    ("baysor",                      "Baysor"),
    ("baysor_prior",                "Baysor (CP prior 0.2)"),
    ("baysor_prior_c05",            "Baysor (CP prior 0.5)"),
    ("baysor_prior_c08",            "Baysor (CP prior 0.8)"),
    ("baysor_prior_c10",            "Baysor (CP prior 1.0)"),
    ("baysor_stardist_prior_c10",   "Baysor (SD prior 1.0)"),
    ("baysor_mesmer_prior_c10",     "Baysor (M prior 1.0)"),
    ("baysor_10x_ranger_prior_c10", "Baysor (10x prior 1.0)"),
    ("cellpose_exp10um",            "Expansion 10µm (CP)"),
    ("cellpose_exp20um",            "Expansion 20µm (CP)"),
    ("stardist_exp10um",            "Expansion 10µm (SD)"),
    ("stardist_exp20um",            "Expansion 20µm (SD)"),
    ("mesmer_exp10um",              "Expansion 10µm (M)"),
    ("mesmer_exp20um",              "Expansion 20µm (M)"),
    ("10x_ranger_exp10um",          "Expansion 10µm (10x)"),
    ("10x_ranger_exp20um",          "Expansion 20µm (10x)"),
    ("watershed_10x",               "Watershed (10x)"),
    ("watershed_stardist",          "Watershed (SD)"),
    ("watershed_mesmer",            "Watershed (M)"),
    ("cellpose_cyto3",              "Cellpose cyto3 (DAPI)"),
    ("cellpose_cyto3_eosin",        "Cellpose cyto3 (DAPI+eosin)"),
    ("cellpose_cyto3_density",      "Cellpose cyto3 (DAPI+density)"),
    ("mesmer_wholecell_eosin",      "Mesmer WC (DAPI+eosin)"),
    ("mesmer_wholecell_density",    "Mesmer WC (DAPI+density)"),
]

METHOD_COLORS = {}
for key, label in EXPANSION_METHODS:
    mc_key = key if key != "10x" else "10x_native"
    if mc_key in _MC:
        METHOD_COLORS[label] = _MC[mc_key]

N_PCS = 30
LEIDEN_RES = 1.0
N_SAMPLE_UMAP = 5_000
GRID_SIZE = 100
RANDOM_STATE = 0


def _reserve_suptitle_space(fig: plt.Figure, inches: float = 1.3) -> None:
    """Push the top row of subplots down to make room for fig.suptitle().

    tight_layout() already reserves just enough room for each panel's own
    ax.set_title(), but knows nothing about fig.suptitle() on top of that,
    so on a tall multi-row grid the suptitle ends up overlapping the top
    row's title. Subtract a fixed inch height (not a fixed fraction) from
    tight_layout()'s own result, so this stays correct regardless of how
    many rows the grid has. Must be called after fig.tight_layout().
    """
    fig.subplots_adjust(top=fig.subplotpars.top - inches / fig.get_figheight())


def _run_expensive_analysis(
    available: list[tuple[str, str]],
    adatas_raw: dict[str, ad.AnnData],
    rng: np.random.Generator,
    space: str = "pca",
) -> dict:
    """PCA fit (or raw tx space), Leiden clustering, UMAP fit/transform.

    This is the slow part of the script (multiple minutes) and doesn't depend
    on anything plot-specific, so the caller caches the returned dict to
    disk and skips straight to plotting on subsequent runs.

    ``space="pca"`` (default): fit a 30-PC PCA on the shared-gene reference,
    exactly as before. ``space="tx"``: skip the PCA fit/transform and work
    directly in the ~380-dim normalized shared-transcript space -- the "same
    tx sub-manifold" for both datasets, with no linear compression step.
    """
    # ---------------------------------------------------------------- load reference
    print("Loading scRNA-seq reference...")
    ref = sc.read_10x_h5(str(REF_PATH))
    ref.var_names_make_unique()
    print(f"  Raw: {ref.n_obs} cells, {ref.n_vars} genes")

    sc.pp.filter_cells(ref, min_genes=200)
    sc.pp.filter_genes(ref, min_cells=3)
    ref = ref[ref.obs["n_genes"] < 6000].copy()
    print(f"  After QC: {ref.n_obs} cells, {ref.n_vars} genes")

    adata_10x_raw = load_method("10x_native")
    xenium_genes = sorted(set(adata_10x_raw.var_names))

    # ---------------------------------------------------------------- shared gene set
    ref_genes = set(ref.var_names)
    xenium_in_ref = set(xenium_genes) & ref_genes
    # Further restrict to genes present in ALL loaded adatas (some new adatas may have
    # filtered out low-count genes that are present in adata_10x but not elsewhere)
    all_adata_genes = set.intersection(*[set(adatas_raw[lbl].var_names) for _, lbl in available])
    shared_genes = sorted(xenium_in_ref & all_adata_genes)
    dropped = xenium_in_ref - all_adata_genes
    if dropped:
        print(f"  Note: {len(dropped)} gene(s) dropped (not in all adatas): {sorted(dropped)}")
    print(f"\nXenium panel genes in reference: {len(shared_genes)} / {len(xenium_genes)}")

    # ---------------------------------------------------------------- fit reference PCA (or raw tx space)
    X_ref = normalize_log(ref[:, shared_genes].X)
    if space == "pca":
        print("Fitting PCA on scRNA-seq reference ({}-gene subset)...".format(len(shared_genes)))
        pca = PCA(n_components=N_PCS, random_state=RANDOM_STATE)
        Z_ref = pca.fit_transform(X_ref)
        var_explained = pca.explained_variance_ratio_.sum()
        print(f"  {N_PCS} PCs explain {var_explained:.1%} of variance in reference")
    else:
        print(f"Using raw normalized shared-transcript space ({len(shared_genes)} genes, no PCA)...")
        Z_ref = X_ref
        var_explained = None

    # ---------------------------------------------------------------- 10x native cell type labels (own-space)
    print("\nClustering 10x native in its own space for cell type labels...")
    adata_10x_own = adata_10x_raw.copy()
    sc.pp.normalize_total(adata_10x_own)
    sc.pp.log1p(adata_10x_own)
    sc.pp.pca(adata_10x_own, n_comps=30, random_state=0)
    sc.pp.neighbors(adata_10x_own, n_neighbors=15, random_state=0)
    sc.tl.leiden(adata_10x_own, resolution=1.0, random_state=0, flavor="igraph")
    adata_10x_own.obs["cell_type"] = adata_10x_own.obs["leiden"].map(CLUSTER_ANNOTATIONS)
    ct_labels_10x = adata_10x_own.obs["cell_type"].values

    # ---------------------------------------------------------------- project all methods into ref space
    print(f"\nProjecting all methods into reference {space} space...")
    projections: dict[str, np.ndarray] = {}
    for key, label in available:
        adata = adatas_raw[label]
        X_norm = normalize_log(adata[:, shared_genes].X)
        projections[label] = pca.transform(X_norm) if space == "pca" else X_norm
        print(f"  {label}: {adata.n_obs} cells projected")

    # ---------------------------------------------------------------- cluster each method in ref space
    print(f"\nClustering each method in reference {space} space (Leiden res={LEIDEN_RES})...")
    ref_leiden: dict[str, np.ndarray] = {}
    for label in projections:
        Z = projections[label]
        tmp = ad.AnnData(
            X=Z,
            obs=pd.DataFrame(index=np.arange(Z.shape[0]).astype(str)),
        )
        sc.pp.neighbors(tmp, use_rep="X", n_neighbors=15, random_state=0)
        sc.tl.leiden(tmp, resolution=LEIDEN_RES, random_state=0, flavor="igraph")
        ref_leiden[label] = tmp.obs["leiden"].values
        n_cl = len(set(ref_leiden[label]))
        print(f"  {label}: {n_cl} clusters")

    # ---------------------------------------------------------------- fit UMAP on reference
    print("\nFitting UMAP on reference subsample...")
    import umap as umap_lib
    idx_ref_sample = rng.choice(len(Z_ref), size=min(N_SAMPLE_UMAP, len(Z_ref)), replace=False)
    reducer = umap_lib.UMAP(n_components=2, n_neighbors=15, min_dist=0.1,
                            random_state=RANDOM_STATE)
    reducer.fit(Z_ref[idx_ref_sample])

    print("Projecting all into shared UMAP...")
    umap_coords: dict[str, np.ndarray] = {"scRNA-seq reference": reducer.transform(Z_ref)}
    for label, Z in projections.items():
        umap_coords[label] = reducer.transform(Z)
        print(f"  {label}: done")

    # ---------------------------------------------------------------- internal-space clustering
    # Used by the summary table to isolate the effect of projecting into the
    # reference space (own-PCA clustering vs. reference-PCA clustering).
    print("\nClustering each method in its own PCA space...")
    internal_leiden: dict[str, pd.Series] = {}
    for key, label in available:
        internal_leiden[label] = cluster_cell_types(
            adatas_raw[label], resolution=LEIDEN_RES, seed=RANDOM_STATE,
        )
        internal_leiden[label].index = internal_leiden[label].index.astype(str)

    xy_10x = np.column_stack([
        adata_10x_own.obs["centroid_x"], adata_10x_own.obs["centroid_y"]
    ])

    return {
        "ref_n_obs": ref.n_obs,
        "shared_genes": shared_genes,
        "var_explained": var_explained,
        "ct_labels_10x": ct_labels_10x,
        "xy_10x": xy_10x,
        "projections": projections,
        "ref_leiden": ref_leiden,
        "umap_coords": umap_coords,
        "internal_leiden": internal_leiden,
    }


class Context:
    """Everything a figure/table function needs, either cached or cheap to derive."""

    def __init__(
        self,
        available: list[tuple[str, str]],
        adatas_raw: dict[str, ad.AnnData],
        rng: np.random.Generator,
        data: dict,
        suffix: str = "",
    ) -> None:
        self.available = available
        self.adatas_raw = adatas_raw
        self.rng = rng
        self.suffix = suffix
        self.ref_n_obs = data["ref_n_obs"]
        self.shared_genes = data["shared_genes"]
        self.var_explained = data["var_explained"]
        self.ct_labels_10x = data["ct_labels_10x"]
        self.xy_10x = data["xy_10x"]
        self.projections = data["projections"]
        self.ref_leiden = data["ref_leiden"]
        self.umap_coords = data["umap_coords"]
        self.internal_leiden = data["internal_leiden"]
        self.ref_xy = self.umap_coords["scRNA-seq reference"]
        self.plot_methods = [(k, l) for k, l in available if k not in NUCLEAR_ONLY]
        self.compare_methods = [(k, l) for k, l in self.plot_methods if l != "10x native"]

    def grid_shape(self) -> tuple[int, int]:
        n_methods = len(self.plot_methods)
        ncols = min(3, n_methods)
        nrows = (n_methods + ncols - 1) // ncols
        return nrows, ncols

    def compute_displacement(self) -> tuple[dict[str, np.ndarray], dict[str, dict[str, np.ndarray]]]:
        """Per-method, and per-method-per-cell-type, displacement in reference PCA space.

        Cheap (KDTree query + Euclidean distance), so every caller just
        recomputes it from the cached projections rather than passing it
        around - keeps each figure/table function independently callable.
        """
        from scipy.spatial import cKDTree

        Z_10x = self.projections["10x native"]
        celltypes = sorted(set(self.ct_labels_10x))
        disp_by_method: dict[str, np.ndarray] = {}
        disp_by_ct: dict[str, dict[str, np.ndarray]] = {}

        for key, label in self.compare_methods:
            adata_m = self.adatas_raw[label]
            Z_m = self.projections[label]
            xy_m = np.column_stack([adata_m.obs["centroid_x"], adata_m.obs["centroid_y"]])
            tree_m = cKDTree(xy_m)
            match_dists, match_idx = tree_m.query(self.xy_10x)
            matched = match_dists < 15

            displacement = np.sqrt(
                ((Z_10x[matched] - Z_m[match_idx[matched]]) ** 2).sum(axis=1)
            )
            disp_by_method[label] = displacement

            ct_disp = {}
            for ct in celltypes:
                ct_mask = (self.ct_labels_10x == ct) & matched
                if ct_mask.sum() < 20:
                    continue
                ct_disp[ct] = np.sqrt(
                    ((Z_10x[ct_mask] - Z_m[match_idx[ct_mask]]) ** 2).sum(axis=1)
                )
            disp_by_ct[label] = ct_disp

        return disp_by_method, disp_by_ct


def _fig_umap(ctx: Context) -> None:
    print("\nRendering cell-by-cell UMAP figure...")
    nrows, ncols = ctx.grid_shape()
    fig, axes = plt.subplots(nrows, ncols, figsize=(8 * ncols, 7 * nrows))
    axes = np.atleast_1d(axes).flatten()

    for i, (key, label) in enumerate(ctx.plot_methods):
        ax = axes[i]
        idx = ctx.rng.choice(len(ctx.ref_xy), size=min(3000, len(ctx.ref_xy)), replace=False)
        ax.scatter(ctx.ref_xy[idx, 0], ctx.ref_xy[idx, 1],
                   c="#DDDDDD", s=2, alpha=0.3, rasterized=True)
        method_xy = ctx.umap_coords[label]
        idx_m = ctx.rng.choice(len(method_xy), size=min(3000, len(method_xy)), replace=False)
        ax.scatter(method_xy[idx_m, 0], method_xy[idx_m, 1],
                   c=METHOD_COLORS.get(label, "#333333"), s=3, alpha=0.4,
                   rasterized=True)
        ax.set_title(label, fontweight="bold")
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")

    for j in range(i + 1, len(axes)):
        axes[j].set_visible(False)

    space_desc = (
        f"PCA fit on {ctx.ref_n_obs:,} scRNA-seq cells, {len(ctx.shared_genes)} genes, "
        f"{ctx.var_explained:.0%} variance explained"
        if ctx.var_explained is not None else
        f"no PCA - raw shared-transcript space, {ctx.ref_n_obs:,} scRNA-seq cells, "
        f"{len(ctx.shared_genes)} genes"
    )
    umap_space = "PCA/UMAP" if ctx.var_explained is not None else "shared-transcript/UMAP"
    fig.suptitle(
        f"Xenium cells projected into scRNA-seq reference {umap_space} space\n"
        f"({space_desc})",
        fontsize=18, fontweight="bold",
    )
    fig.tight_layout()
    _reserve_suptitle_space(fig)
    fig.savefig(FIGURES / f"ref_projection_umap{ctx.suffix}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved ref_projection_umap{ctx.suffix}.png")


def _fig_density(ctx: Context) -> None:
    print("\nComputing density ratios vs scRNA-seq reference...")
    nrows, ncols = ctx.grid_shape()
    plot_methods = ctx.plot_methods
    umap_coords = ctx.umap_coords
    ref_xy = ctx.ref_xy
    rng = ctx.rng
    all_u = np.concatenate([ref_xy] + [umap_coords[l] for _, l in plot_methods])
    x_min, x_max = np.percentile(all_u[:, 0], [1, 99])
    y_min, y_max = np.percentile(all_u[:, 1], [1, 99])
    gx, gy = np.meshgrid(np.linspace(x_min, x_max, GRID_SIZE),
                         np.linspace(y_min, y_max, GRID_SIZE))
    dens_ref = density_grid(ref_xy, gx, gy)
    eps = dens_ref.max() * 1e-4

    fig, axes = plt.subplots(nrows, ncols, figsize=(8 * ncols, 7 * nrows))
    axes = np.atleast_1d(axes).flatten()
    vmax = 3.0

    for i, (key, label) in enumerate(plot_methods):
        ax = axes[i]
        d = density_grid(umap_coords[label], gx, gy)
        log2r = np.log2((d + eps) / (dens_ref + eps))
        norm = mcolors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
        im = ax.pcolormesh(gx, gy, log2r, cmap="RdBu_r", norm=norm,
                           shading="auto", rasterized=True)
        idx = rng.choice(len(ref_xy), size=min(1500, len(ref_xy)), replace=False)
        ax.scatter(ref_xy[idx, 0], ref_xy[idx, 1],
                   c="white", s=1, alpha=0.15, rasterized=True)
        plt.colorbar(im, ax=ax, label="log₂(Xenium / scRNA-seq density)")
        ax.set_title(label, fontweight="bold")
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min, y_max)

    for j in range(i + 1, len(axes)):
        axes[j].set_visible(False)

    fig.suptitle(
        "Density distortion vs. scRNA-seq reference\n"
        "Red = Xenium enriched  |  Blue = Xenium depleted",
        fontsize=18, fontweight="bold",
    )
    fig.tight_layout()
    _reserve_suptitle_space(fig)
    fig.savefig(FIGURES / f"ref_projection_density{ctx.suffix}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved ref_projection_density{ctx.suffix}.png")


def _fig_ref_clustering(ctx: Context) -> None:
    print("\nRendering reference-space clustering UMAPs...")
    nrows, ncols = ctx.grid_shape()
    plot_methods = ctx.plot_methods
    umap_coords = ctx.umap_coords
    ref_leiden = ctx.ref_leiden
    rng = ctx.rng
    fig, axes = plt.subplots(nrows, ncols, figsize=(8 * ncols, 7 * nrows))
    axes = np.atleast_1d(axes).flatten()

    for i, (key, label) in enumerate(plot_methods):
        ax = axes[i]
        method_xy = umap_coords[label]
        clusters = ref_leiden[label]
        n_cl = len(set(clusters))
        cmap = plt.colormaps.get_cmap("tab20").resampled(n_cl)
        cluster_ids = sorted(set(clusters), key=lambda c: int(c))
        color_map = {c: cmap(j) for j, c in enumerate(cluster_ids)}
        colors = [color_map[c] for c in clusters]

        idx_m = rng.choice(len(method_xy), size=min(5000, len(method_xy)), replace=False)
        ax.scatter(method_xy[idx_m, 0], method_xy[idx_m, 1],
                   c=[colors[k] for k in idx_m], s=3, alpha=0.5, rasterized=True)
        ax.set_title(f"{label}\n({n_cl} clusters)", fontweight="bold")
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")

    for j in range(i + 1, len(axes)):
        axes[j].set_visible(False)

    fig.suptitle(
        f"Leiden clustering in reference space (resolution {LEIDEN_RES})\n"
        "Each method's cells clustered in the same scRNA-seq-derived coordinate system",
        fontsize=18, fontweight="bold",
    )
    fig.tight_layout()
    _reserve_suptitle_space(fig)
    fig.savefig(FIGURES / f"ref_projection_ref_clustering{ctx.suffix}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved ref_projection_ref_clustering{ctx.suffix}.png")


def _fig_ari(ctx: Context) -> None:
    print("\nComputing pairwise ARI in reference space...")
    from scipy.spatial import cKDTree

    plot_methods = ctx.plot_methods
    adatas_raw = ctx.adatas_raw
    ref_leiden = ctx.ref_leiden
    method_labels = [l for _, l in plot_methods]
    n = len(method_labels)
    ari_matrix = np.zeros((n, n))

    for i_m, label_a in enumerate(method_labels):
        adata_a = adatas_raw[label_a]
        xy_a = np.column_stack([adata_a.obs["centroid_x"], adata_a.obs["centroid_y"]])
        tree_a = cKDTree(xy_a)
        clusters_a = ref_leiden[label_a]

        for j_m, label_b in enumerate(method_labels):
            if i_m == j_m:
                ari_matrix[i_m, j_m] = 1.0
                continue
            if j_m < i_m:
                ari_matrix[i_m, j_m] = ari_matrix[j_m, i_m]
                continue

            adata_b = adatas_raw[label_b]
            xy_b = np.column_stack([adata_b.obs["centroid_x"], adata_b.obs["centroid_y"]])
            clusters_b = ref_leiden[label_b]

            dists, idx_match = tree_a.query(xy_b)
            matched = dists < 15
            if matched.sum() < 100:
                ari_matrix[i_m, j_m] = np.nan
                continue

            ari_val = adjusted_rand_score(
                clusters_a[idx_match[matched]],
                clusters_b[matched],
            )
            ari_matrix[i_m, j_m] = ari_val
            ari_matrix[j_m, i_m] = ari_val
            print(f"  {label_a} vs {label_b}: ARI = {ari_val:.3f}")

    fig, ax = plt.subplots(figsize=(max(18, n * 0.75), max(16, n * 0.65)))
    im = ax.imshow(ari_matrix, cmap="YlOrRd", vmin=0, vmax=1)
    ax.set_xticks(range(n))
    ax.set_xticklabels(method_labels, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(n))
    ax.set_yticklabels(method_labels, fontsize=8)

    for i_m in range(n):
        for j_m in range(n):
            val = ari_matrix[i_m, j_m]
            if not np.isnan(val):
                ax.text(j_m, i_m, f"{val:.2f}", ha="center", va="center",
                        fontsize=12, fontweight="bold",
                        color="white" if val > 0.6 else "black")

    plt.colorbar(im, ax=ax, label="Adjusted Rand Index", shrink=0.8)
    ax.set_title(
        "Pairwise ARI: Leiden clustering in scRNA-seq reference space\n"
        "(matched cells by nearest centroid, <15 µm)",
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(FIGURES / f"ref_projection_ari{ctx.suffix}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved ref_projection_ari{ctx.suffix}.png")


def _fig_spatial(ctx: Context) -> None:
    print("\nRendering spatial maps of reference-space clusters...")
    plot_methods = ctx.plot_methods
    adatas_raw = ctx.adatas_raw
    ref_leiden = ctx.ref_leiden

    spatial_methods = [
        (k, l) for k, l in plot_methods
        if l in ("10x native", "Voronoi (M)", "Baysor", "Baysor (M prior 1.0)")
    ]
    if not spatial_methods:
        spatial_methods = plot_methods[:4]

    n_sp = len(spatial_methods)
    fig, axes = plt.subplots(1, n_sp, figsize=(7 * n_sp, 6))
    axes = np.atleast_1d(axes).flatten()

    for i, (key, label) in enumerate(spatial_methods):
        ax = axes[i]
        adata = adatas_raw[label]
        clusters = ref_leiden[label]
        n_cl = len(set(clusters))
        cmap = plt.colormaps.get_cmap("tab20").resampled(n_cl)
        cluster_ids = sorted(set(clusters), key=lambda c: int(c))
        color_map = {c: cmap(j) for j, c in enumerate(cluster_ids)}
        colors = [color_map[c] for c in clusters]

        ax.scatter(adata.obs["centroid_x"], adata.obs["centroid_y"],
                   c=colors, s=1, alpha=0.6, rasterized=True)
        ax.set_title(f"{label}\n({n_cl} ref-space clusters)", fontweight="bold")
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
        ax.set_aspect("equal")
        ax.invert_yaxis()

    fig.suptitle(
        "Reference-space Leiden clusters mapped back to tissue coordinates",
        fontsize=18, fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(FIGURES / f"ref_projection_spatial{ctx.suffix}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved ref_projection_spatial{ctx.suffix}.png")


def _fig_displacement(ctx: Context) -> None:
    # For each comparison method, match cells to 10x native by nearest centroid,
    # then measure how far the same cell moves in reference PCA space.
    print("\nComputing matched-cell displacement in reference PCA space...")
    compare_methods = ctx.compare_methods
    celltypes = sorted(set(ctx.ct_labels_10x))
    disp_by_method, disp_by_ct = ctx.compute_displacement()
    for label, displacement in disp_by_method.items():
        print(f"  {label}: {len(displacement)} matched, "
              f"median displacement = {np.median(displacement):.2f}")

    # --- violin: displacement by method ---
    fig, ax = plt.subplots(figsize=(max(22, len(compare_methods) * 0.9), 9))
    labels_ordered = [l for l in [l for _, l in compare_methods]]
    data = [disp_by_method[l] for l in labels_ordered]
    parts = ax.violinplot(data, positions=range(len(labels_ordered)),
                          showmedians=True, showextrema=False)
    bodies = cast(list[PolyCollection], parts["bodies"])
    for i, pc in enumerate(bodies):
        pc.set_facecolor(METHOD_COLORS.get(labels_ordered[i], "#999999"))
        pc.set_alpha(0.7)
    parts["cmedians"].set_color("black")
    ax.set_xticks(range(len(labels_ordered)))
    ax.set_xticklabels(labels_ordered, rotation=45, ha="right")
    ax.set_ylabel("Displacement from 10x native position")
    dist_desc = "30-PC Euclidean distance" if ctx.var_explained is not None else "raw shared-tx Euclidean distance"
    ax.set_title(
        "How far does the same cell move in reference space depending on segmentation method?\n"
        f"(matched cells by nearest centroid, <15 µm; {dist_desc})",
        fontweight="bold",
    )
    fig.tight_layout()
    # pad_inches keeps the long rotated y-axis label from getting clipped by
    # a too-tight bbox crop (matplotlib underestimates its extent otherwise).
    fig.savefig(FIGURES / f"ref_projection_displacement{ctx.suffix}.png", dpi=150, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)
    print(f"Saved ref_projection_displacement{ctx.suffix}.png")

    # --- grouped bar: displacement by cell type ---
    n_ct = len(celltypes)
    n_meth = len(disp_by_ct)
    fig, ax = plt.subplots(figsize=(max(20, n_ct * 1.5), 9))
    x_pos = np.arange(n_ct)
    width = 0.8 / max(n_meth, 1)

    for i, (label, ct_disp) in enumerate(disp_by_ct.items()):
        medians = [float(np.median(ct_disp[ct])) if ct in ct_disp else 0
                   for ct in celltypes]
        ax.bar(x_pos + i * width, medians, width,
               color=METHOD_COLORS.get(label, "#333333"),
               label=label, alpha=0.85)

    ax.set_xticks(x_pos + width * n_meth / 2)
    ax.set_xticklabels(celltypes, rotation=45, ha="right")
    ax.set_ylabel("Median displacement from 10x native")
    ax.set_title(
        "Per-cell-type displacement in scRNA-seq reference space\n"
        "(how far segmentation method choice moves matched cells from their 10x native "
        f"position; {dist_desc})",
        fontweight="bold",
    )
    ax.legend(fontsize=10, loc="upper right", ncol=2)
    # subplots_adjust(top=...) instead of tight_layout(): the two-line title
    # + long rotated ylabel combination overlaps under tight_layout() here.
    fig.subplots_adjust(top=0.82)
    fig.savefig(
        FIGURES / f"ref_projection_displacement_by_ct{ctx.suffix}.png", dpi=150,
        bbox_inches="tight", pad_inches=0.3,
    )
    plt.close(fig)
    print(f"Saved ref_projection_displacement_by_ct{ctx.suffix}.png")


def _write_summary_table(ctx: Context) -> None:
    from scipy.spatial import cKDTree

    available = ctx.available
    adatas_raw = ctx.adatas_raw
    ref_leiden = ctx.ref_leiden
    internal_leiden = ctx.internal_leiden
    disp_by_method, _ = ctx.compute_displacement()

    # ARI vs 10x native's internal clustering (fixed anchor).
    # "Before": method X in own PCA vs 10x native in own PCA.
    # "After":  method X in ref PCA vs 10x native in own PCA.
    # Delta isolates the effect of projecting method X into the reference space.
    xy_10x_sum = np.column_stack([
        adatas_raw["10x native"].obs["centroid_x"],
        adatas_raw["10x native"].obs["centroid_y"],
    ])
    tree_10x_sum = cKDTree(xy_10x_sum)
    tenx_internal = internal_leiden["10x native"]

    ari_before: dict[str, float] = {}
    ari_after: dict[str, float] = {}
    for key, label in available:
        if label == "10x native":
            ari_before[label] = 1.0
            ari_after[label] = adjusted_rand_score(
                tenx_internal.values,
                ref_leiden[label],
            )
            continue
        xy_m = np.column_stack([
            adatas_raw[label].obs["centroid_x"],
            adatas_raw[label].obs["centroid_y"],
        ])
        dists, idx_match = tree_10x_sum.query(xy_m)
        matched = dists < 15
        tenx_matched = tenx_internal.values[idx_match[matched]]
        ari_before[label] = adjusted_rand_score(
            tenx_matched,
            internal_leiden[label].values[matched],
        )
        ari_after[label] = adjusted_rand_score(
            tenx_matched,
            ref_leiden[label][matched],
        )

    print("\n" + "=" * 95)
    print("SUMMARY: ARI vs 10x native (own-PCA clustering) - before and after projection")
    print("=" * 95)
    print(f"{'Method':<30} {'Ref clusters':>12}  {'ARI (before)':>12}  {'ARI (after)':>12}  {'ΔARI':>7}  {'Med. disp.':>11}")
    print("-" * 90)
    summary_rows = []
    for key, label in available:
        n_cl = len(set(ref_leiden[label]))
        med_disp = (float(np.median(disp_by_method[label]))
                    if label in disp_by_method else None)
        med_d_str = f"{med_disp:.2f}" if med_disp is not None else "-"
        ab = ari_before[label]
        aa = ari_after[label]
        d_ari = aa - ab
        print(f"{label:<30} {n_cl:>12}  {ab:>12.3f}  {aa:>12.3f}  {d_ari:>+7.3f}  {med_d_str:>11}")
        summary_rows.append({
            "method_key": key if key != "10x" else "10x_native",
            "method_label": label,
            "n_ref_clusters": n_cl,
            "ari_own_vs_10x": ab,
            "ari_ref_vs_10x": aa,
            "delta_ari": d_ari,
            "median_displacement": med_disp,
        })

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    summary_df = pd.DataFrame(summary_rows)
    out_name = f"scrna_ref_projection_summary{ctx.suffix}.csv"
    summary_df.to_csv(TABLES_DIR / out_name, index=False)
    print(f"\nSaved summary to results/tables/{out_name}")


FIGURE_FUNCS = {
    "umap": _fig_umap,
    "density": _fig_density,
    "ref_clustering": _fig_ref_clustering,
    "ari": _fig_ari,
    "spatial": _fig_spatial,
    "displacement": _fig_displacement,
    "summary": _write_summary_table,
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--recompute", action="store_true",
        help="Ignore results/cache/ref_projection_analysis.pkl and redo the "
             "full PCA/Leiden/UMAP analysis instead of reusing the cache.",
    )
    parser.add_argument(
        "--figure", nargs="+", choices=[*FIGURE_FUNCS, "all"], default=["all"],
        help="Which output(s) to (re)generate. Default: all. Each one is "
             "independent, so e.g. '--figure displacement' only touches "
             "ref_projection_displacement*.png, not the other 5 outputs.",
    )
    parser.add_argument(
        "--space", choices=["pca", "tx"], default="pca",
        help="'pca' (default): fit a 30-PC PCA on the shared-gene reference, "
             "exactly as before. 'tx': skip PCA entirely and compare methods "
             "directly in the ~380-dim normalized shared-transcript space -- "
             "the 'same tx sub-manifold' for both datasets. Writes to "
             "*_tx-suffixed files and a separate cache, so a tx-mode run can "
             "never clobber the headline pca-mode outputs cited in "
             "FULL_PROJECT.md.",
    )
    args = parser.parse_args()
    suffix = "_tx" if args.space == "tx" else ""
    cache_path = (
        CACHE_PATH if args.space == "pca"
        else CACHE_PATH.with_name(CACHE_PATH.stem + "_tx" + CACHE_PATH.suffix)
    )

    FIGURES.mkdir(parents=True, exist_ok=True)
    sc.settings.verbosity = 0
    apply_style(scatter=True)
    rng = np.random.default_rng(RANDOM_STATE)

    print("Loading Xenium AnnData files...")
    available: list[tuple[str, str]] = []
    adatas_raw: dict[str, ad.AnnData] = {}
    for key, label in EXPANSION_METHODS:
        load_key = key if key != "10x" else "10x_native"  # see mc_key above
        if method_exists(load_key):
            adatas_raw[label] = load_method(load_key)
            available.append((key, label))
            print(f"  {label}: {adatas_raw[label].n_obs} cells")
        else:
            print(f"  {label}: skipped (not found)")

    if cache_path.exists() and not args.recompute:
        print(f"\nLoading cached analysis from {cache_path} (pass --recompute to redo it)...")
        with open(cache_path, "rb") as f:
            data = pickle.load(f)
    else:
        data = _run_expensive_analysis(available, adatas_raw, rng, space=args.space)
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with open(cache_path, "wb") as f:
            pickle.dump(data, f)
        print(f"\nCached analysis to {cache_path}")

    ctx = Context(available, adatas_raw, rng, data, suffix=suffix)

    selected = list(FIGURE_FUNCS) if "all" in args.figure else args.figure
    for name in selected:
        FIGURE_FUNCS[name](ctx)

    print("\nDone.")


if __name__ == "__main__":
    main()
