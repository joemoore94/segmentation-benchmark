"""Regenerate celltype_spatial_by_method.png.

Five representative methods over the same tissue, each cell colored by type
using marker gene scoring (sc.tl.score_genes → argmax). Legend is placed to
the right of the panels rather than below, which makes cell type labels
readable at normal figure sizes.

Usage::

    conda run -n segbench python scripts/make_celltype_spatial.py
"""
from __future__ import annotations

from pathlib import Path
import sys

import anndata as ad
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

REPO = Path(__file__).resolve().parents[1]
ROI_DIR = REPO / "data" / "processed" / "roi"
FIGURES = REPO / "results" / "figures"
sys.path.insert(0, str(REPO / "src"))

from segbench.constants import CELLTYPE_COLORS
from segbench.style import apply_style

CANONICAL_MARKERS: dict[str, list[str]] = {
    "Luminal epithelial": ["EPCAM", "KRT7", "KRT8", "GATA3", "ESR1", "PGR", "FOXA1", "MUC1", "ANKRD30A", "TACSTD2", "CCND1"],
    "Myoepithelial":      ["KRT14", "KRT5", "ACTA2", "MYLK", "DST"],
    "T cells":            ["CD3E", "CD3G", "TRAC", "TRBC1", "CD96", "IL7R", "CCL5"],
    "B cells":            ["MS4A1", "CD79A", "CD79B", "BANK1", "CD19"],
    "Plasma cells":       ["MZB1", "SLAMF7", "TENT5C", "TNFRSF17"],
    "Macrophages":        ["CD14", "CD68", "CD163", "AIF1", "LYZ", "FCER1G"],
    "CAFs":               ["LUM", "SFRP4", "FBLN1", "CCDC80", "THBS2", "MMP2", "PDGFRA"],
    "Smooth muscle":      ["MYH11", "ACTA2", "MYLK", "RGS5", "CAV1"],
    "Endothelial":        ["PECAM1", "VWF", "AQP1", "CD93", "CLEC14A"],
    "Adipocytes":         ["ADIPOQ", "PLIN1", "PPARG", "LPL", "G0S2"],
}

PLOT_METHODS = [
    ("10x",              "10x native"),
    ("voronoi",          "Voronoi (CP)"),
    ("voronoi_mesmer",   "Voronoi (M)"),
    ("baysor_prior_c10", "Baysor (CP prior 1.0)"),
    ("baysor",           "Baysor"),
]


def score_and_assign(adata_raw: ad.AnnData, gene_universe: set[str]) -> pd.Series:
    a = adata_raw.copy()
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    scores: dict[str, np.ndarray] = {}
    for ct, markers in CANONICAL_MARKERS.items():
        valid = [g for g in markers if g in gene_universe]
        if len(valid) < 2:
            continue
        sc.tl.score_genes(a, valid, score_name=f"score_{ct}")
        scores[ct] = a.obs[f"score_{ct}"].values
    return pd.DataFrame(scores, index=a.obs_names).idxmax(axis=1)


def main() -> None:
    sc.settings.verbosity = 0
    apply_style(scatter=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    adatas: dict[str, ad.AnnData] = {}
    available: list[tuple[str, str]] = []
    for key, label in PLOT_METHODS:
        fname = "adata_10x.h5ad" if key == "10x" else f"adata_{key}.h5ad"
        path = ROI_DIR / fname
        if not path.exists():
            print(f"  {label}: skipped (not found)")
            continue
        adatas[label] = ad.read_h5ad(path)
        available.append((key, label))
        print(f"  {label}: {adatas[label].n_obs} cells")

    gene_universe = set.intersection(*[set(adatas[lbl].var_names) for _, lbl in available])
    print(f"Shared genes: {len(gene_universe)}")

    cell_types: dict[str, pd.Series] = {}
    for key, label in available:
        print(f"Scoring {label}...")
        cell_types[label] = score_and_assign(adatas[label], gene_universe)

    n = len(available)
    legend_width = 2.0
    fig, axes = plt.subplots(1, n, figsize=(6 * n + legend_width, 7))
    if n == 1:
        axes = [axes]

    for ax, (key, label) in zip(axes, available):
        adata = adatas[label]
        ct_series = cell_types[label]
        for ct in CELLTYPE_COLORS:
            mask = ct_series == ct
            if mask.sum() == 0:
                continue
            ax.scatter(
                adata.obs.loc[mask, "centroid_x"],
                adata.obs.loc[mask, "centroid_y"],
                c=[CELLTYPE_COLORS[ct]], s=3, alpha=0.5,
                rasterized=True,
            )
        ax.set_title(label, fontweight="bold")
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
        ax.set_aspect("equal")
        ax.invert_yaxis()

    handles = [mpatches.Patch(color=CELLTYPE_COLORS[ct], label=ct) for ct in CELLTYPE_COLORS]
    fig.legend(
        handles=handles,
        loc="center right",
        fontsize=11,
        bbox_to_anchor=(1.0, 0.5),
        framealpha=0.9,
        title="Cell type",
        title_fontsize=12,
        handlelength=1.2,
        handleheight=1.2,
    )
    fig.suptitle("Cell type annotation across segmentation methods", fontweight="bold", fontsize=14)
    fig.tight_layout(rect=[0, 0, 1 - legend_width / (6 * n + legend_width), 1])
    fig.savefig(FIGURES / "celltype_spatial_by_method.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved celltype_spatial_by_method.png")


if __name__ == "__main__":
    main()
