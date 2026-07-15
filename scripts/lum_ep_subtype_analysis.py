"""Luminal epithelial subtype analysis on a segmentation method.

Two questions:
1. What markers differentiate the lum ep subclusters (0, 1, 3, 8 at res=1.0
   for 10x native -- pass --clusters for other methods, where cluster IDs
   at res=1.0 may not correspond to the same populations)?
2. At what Leiden resolution do these subclusters first split?

Caveat for non-10x-native methods: the "All cells by type" UMAP panel colors
by CLUSTER_ANNOTATIONS, a cluster-ID -> label mapping derived from 10x
native's own Leiden numbering. A different method's cluster IDs don't
correspond to the same populations (see --clusters above), so that panel's
colors are only reliable for whichever cluster(s) you passed via --clusters
-- other regions may be mislabeled by coincidental ID overlap. The
resolution-sweep and marker-DE results (this script's actual outputs) don't
depend on CLUSTER_ANNOTATIONS and aren't affected.

Usage::

    conda run -n segan python scripts/lum_ep_subtype_analysis.py
    conda run -n segan python scripts/lum_ep_subtype_analysis.py --method baysor
    conda run -n segan python scripts/lum_ep_subtype_analysis.py --method baysor --clusters 0,2,5
"""

import argparse
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from segbench.segan.constants import CLUSTER_ANNOTATIONS
from segbench.segan.load import load_method

parser = argparse.ArgumentParser()
parser.add_argument("--method", default="10x_native",
                     help="Method key to load via segan.load.load_method (default: 10x_native)")
parser.add_argument("--clusters", default="0,1,3,8",
                     help="Comma-separated Leiden cluster IDs (at res=1.0) to treat as "
                          "luminal epithelial -- these are 10x-native-derived defaults; "
                          "check cell_type annotations for other methods before reusing them")
args = parser.parse_args()

RESULTS = Path(__file__).resolve().parents[1] / "results"
FIG_DIR = RESULTS / "figures" / "lum_ep_subtypes"
TABLE_DIR = RESULTS / "tables"
FIG_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)

LUM_EP_CLUSTERS = set(args.clusters.split(","))
METHOD_TAG = args.method

# The default method (10x_native) writes plain, unsuffixed figure names to
# match what's already tracked under results/figures/lum_ep_subtypes/; every
# other method gets a "_{METHOD_TAG}" suffix. Tables always carry a suffix,
# but the default method uses the short alias "_10x" (not "_10x_native") —
# matching the tracked results/tables/lum_ep_*_10x.csv files.
FIG_SUFFIX = "" if METHOD_TAG == "10x_native" else f"_{METHOD_TAG}"
TABLE_SUFFIX = "_10x" if METHOD_TAG == "10x_native" else f"_{METHOD_TAG}"


def preprocess(adata: ad.AnnData, resolution: float = 1.0) -> ad.AnnData:
    a = adata.copy()
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.pca(a, n_comps=30, random_state=0)
    sc.pp.neighbors(a, n_neighbors=15, random_state=0)
    sc.tl.leiden(a, resolution=resolution, random_state=0, flavor="igraph")
    return a


# ── Load and cluster at reference resolution ─────────────────────────────
raw = load_method(METHOD_TAG)
adata = preprocess(raw, resolution=1.0)
sc.tl.umap(adata, random_state=0)

adata.obs["cell_type"] = adata.obs["leiden"].map(CLUSTER_ANNOTATIONS).astype("category")
print(f"Total cells: {adata.n_obs}")
print(f"Leiden clusters at res=1.0: {adata.obs['leiden'].nunique()}")

lum_mask = adata.obs["leiden"].isin(LUM_EP_CLUSTERS)
n_lum = lum_mask.sum()
print(f"\nLuminal epithelial cells (clusters {sorted(LUM_EP_CLUSTERS)}): {n_lum}")
print(adata.obs.loc[lum_mask, "leiden"].value_counts().sort_index())

# ── 1. DE between lum ep subclusters (needs >=2 subclusters to contrast) ──
lum = adata[lum_mask].copy()
lum.obs["subcluster"] = lum.obs["leiden"].copy()

if lum.obs["subcluster"].nunique() < 2:
    print(f"\nOnly one luminal epithelial subcluster ({sorted(LUM_EP_CLUSTERS)[0]}) at "
          "res=1.0 -- skipping between-subcluster DE (nothing to contrast); "
          "proceeding to the resolution sweep.")
else:
    sc.tl.rank_genes_groups(lum, groupby="subcluster", method="wilcoxon",
                            use_raw=False)

    print("\n=== Top 10 markers per luminal epithelial subcluster ===")
    top_n = 10
    result_df = sc.get.rank_genes_groups_df(lum, group=None)
    for cluster_id in sorted(LUM_EP_CLUSTERS):
        sub = result_df[result_df["group"] == cluster_id].head(top_n)
        print(f"\nCluster {cluster_id} ({lum.obs['subcluster'].value_counts()[cluster_id]} cells):")
        for _, row in sub.iterrows():
            print(f"  {row['names']:12s}  logFC={row['logfoldchanges']:+.2f}  "
                  f"pval_adj={row['pvals_adj']:.2e}  score={row['scores']:.1f}")

    result_df.to_csv(TABLE_DIR / f"lum_ep_subcluster_markers{TABLE_SUFFIX}.csv", index=False)

    # Dotplot of top markers
    top_genes = {}
    for c in sorted(LUM_EP_CLUSTERS):
        genes = result_df[result_df["group"] == c].head(5)["names"].tolist()
        top_genes[c] = genes

    all_top_genes = []
    for c in sorted(LUM_EP_CLUSTERS):
        for g in top_genes[c]:
            if g not in all_top_genes:
                all_top_genes.append(g)

    fig, ax = plt.subplots(figsize=(12, 5))
    sc.pl.dotplot(lum, var_names=all_top_genes, groupby="subcluster",
                  ax=ax, show=False)
    plt.suptitle(f"Top markers per luminal epithelial subcluster ({METHOD_TAG}, res=1.0)",
                 y=1.02)
    plt.tight_layout()
    plt.savefig(FIG_DIR / f"lum_ep_subcluster_dotplot{FIG_SUFFIX}.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"\nSaved dotplot → {FIG_DIR / f'lum_ep_subcluster_dotplot{FIG_SUFFIX}.png'}")

    # Heatmap of top markers
    sc.pl.rank_genes_groups_heatmap(lum, n_genes=8, groupby="subcluster",
                                    show=False, use_raw=False)
    plt.savefig(FIG_DIR / f"lum_ep_subcluster_heatmap{FIG_SUFFIX}.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Saved heatmap → {FIG_DIR / f'lum_ep_subcluster_heatmap{FIG_SUFFIX}.png'}")

# UMAP colored by subcluster (lum ep cells only)
fig, axes = plt.subplots(1, 2, figsize=(14, 5))
sc.pl.umap(adata, color="cell_type", ax=axes[0], show=False, title="All cells by type")
sc.pl.umap(adata, color="leiden", ax=axes[1], show=False,
           title="All cells by Leiden cluster (res=1.0)",
           groups=list(LUM_EP_CLUSTERS),
           na_color="lightgrey", na_in_legend=False)
plt.tight_layout()
plt.savefig(FIG_DIR / f"lum_ep_umap_context{FIG_SUFFIX}.png", dpi=200, bbox_inches="tight")
plt.close()
print(f"Saved UMAP context → {FIG_DIR / f'lum_ep_umap_context{FIG_SUFFIX}.png'}")

# ── 2. Resolution sweep: when do lum ep clusters split? ──────────────────
resolutions = np.arange(0.1, 2.05, 0.1)
sweep_results = []

for res in resolutions:
    a = preprocess(raw, resolution=res)
    a.obs["cell_type"] = a.obs["leiden"].map(
        lambda x: CLUSTER_ANNOTATIONS.get(x, "Unknown")
    )
    n_clusters = a.obs["leiden"].nunique()

    lum_labels = a.obs.loc[lum_mask, "leiden"]
    n_lum_clusters = lum_labels.nunique()
    lum_cluster_sizes = lum_labels.value_counts().to_dict()

    sweep_results.append({
        "resolution": round(res, 1),
        "total_clusters": n_clusters,
        "lum_ep_clusters": n_lum_clusters,
        "lum_ep_cluster_sizes": lum_cluster_sizes,
    })
    print(f"res={res:.1f}: {n_clusters} total clusters, "
          f"{n_lum_clusters} contain lum ep cells "
          f"(sizes: {dict(sorted(lum_cluster_sizes.items(), key=lambda x: -x[1]))})")

sweep_df = pd.DataFrame([
    {"resolution": r["resolution"],
     "total_clusters": r["total_clusters"],
     "lum_ep_clusters": r["lum_ep_clusters"]}
    for r in sweep_results
])
sweep_df.to_csv(TABLE_DIR / f"lum_ep_resolution_sweep{TABLE_SUFFIX}.csv", index=False)

# Plot resolution sweep
fig, ax1 = plt.subplots(figsize=(8, 4))
ax1.plot(sweep_df["resolution"], sweep_df["total_clusters"],
         "o-", color="steelblue", label="Total clusters")
ax1.set_xlabel("Leiden resolution")
ax1.set_ylabel("Total clusters", color="steelblue")
ax1.tick_params(axis="y", labelcolor="steelblue")

ax2 = ax1.twinx()
ax2.plot(sweep_df["resolution"], sweep_df["lum_ep_clusters"],
         "s-", color="orchid", label="Lum ep subclusters")
ax2.set_ylabel("Luminal epithelial subclusters", color="orchid")
ax2.tick_params(axis="y", labelcolor="orchid")

ax1.axvline(1.0, color="grey", ls="--", alpha=0.5, label="res=1.0 (default)")
ax1.set_title(f"Leiden resolution sweep — luminal epithelial splitting ({METHOD_TAG})")
fig.legend(loc="upper left", bbox_to_anchor=(0.12, 0.88))
plt.tight_layout()
plt.savefig(FIG_DIR / f"lum_ep_resolution_sweep{FIG_SUFFIX}.png", dpi=200, bbox_inches="tight")
plt.close()
print(f"\nSaved resolution sweep → {FIG_DIR / f'lum_ep_resolution_sweep{FIG_SUFFIX}.png'}")

print("\nDone.")
