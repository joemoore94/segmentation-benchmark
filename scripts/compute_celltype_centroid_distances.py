"""Compute cell-type centroid distances for all methods vs scRNA-seq reference.

Uses `sc.tl.score_genes`-based cell-type assignment (resolution-independent),
skipping the expensive Leiden-resolution sweep and pairwise matrix used by
the cluster-centroid-distance analysis. Writes (and overwrites)
celltype_centroid_distance.csv.

Reads:  reference_data/scrna_3p_filtered_feature_bc_matrix.h5
        data/processed/roi/adata_*.h5ad
Writes: results/tables/celltype_centroid_distance.csv
        results/tables/celltype_centroid_distance_summary.csv
        (with --space tx: celltype_centroid_distance_tx.csv,
         celltype_centroid_distance_summary_tx.csv)

Usage:
    conda run -n segan python scripts/compute_celltype_centroid_distances.py
    conda run -n segan python scripts/compute_celltype_centroid_distances.py --space tx
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.decomposition import PCA

from segbench.segan.compare import normalize_log, score_and_assign
from segbench.segan.constants import METHOD_LABELS
from segbench.segan.load import load_method, method_exists

REPO = Path(__file__).resolve().parents[1]
REF_PATH = REPO / "reference_data" / "scrna_3p_filtered_feature_bc_matrix.h5"
TABLES = REPO / "results" / "tables"

N_PCS = 30
RANDOM_STATE = 0

# Every implemented method (nuclear-only, expansion, whole-cell, Baysor sweep) —
# this script covers the full roster, not just MAIN_METHODS, since it also
# feeds the recovery-section comparisons.
METHODS = list(METHOD_LABELS.keys())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--space", choices=["pca", "tx"], default="pca",
        help="'pca' (default): fit a 30-PC PCA on the shared-gene reference "
             "and compare methods in PC space, exactly as before. 'tx': skip "
             "PCA entirely and compare methods directly in the ~380-dim "
             "normalized shared-transcript space -- the 'same tx sub-"
             "manifold' for both datasets, with no linear compression step "
             "in between. Writes to *_tx-suffixed files so it never touches "
             "the headline pca-mode outputs cited in FULL_PROJECT.md.",
    )
    args = parser.parse_args()
    suffix = "_tx" if args.space == "tx" else ""

    TABLES.mkdir(parents=True, exist_ok=True)
    sc.settings.verbosity = 0

    print("Loading scRNA-seq reference...")
    ref = sc.read_10x_h5(str(REF_PATH))
    ref.var_names_make_unique()
    sc.pp.filter_cells(ref, min_genes=200)
    sc.pp.filter_genes(ref, min_cells=3)
    ref = ref[ref.obs["n_genes"] < 6000].copy()
    print(f"  {ref.n_obs} cells, {ref.n_vars} genes after QC")

    print("\nLoading Xenium adatas...")
    adatas: dict[str, ad.AnnData] = {}
    available: list[tuple[str, str]] = []
    for key in METHODS:
        if not method_exists(key):
            print(f"  {key}: skipped (not found)")
            continue
        label = METHOD_LABELS.get(key, key)
        adatas[label] = load_method(key)
        available.append((key, label))
        print(f"  {label}: {adatas[label].n_obs} cells")

    # Shared genes: reference ∩ all adatas (prevents KeyError for genes absent in new adatas)
    ref_genes = set(ref.var_names)
    all_adata_genes = set.intersection(*[set(adatas[lbl].var_names) for _, lbl in available])
    shared_genes = sorted(ref_genes & all_adata_genes)
    print(f"\nShared genes (ref ∩ all methods): {len(shared_genes)}")

    X_ref = normalize_log(ref[:, shared_genes].X)
    if args.space == "pca":
        print(f"Fitting PCA on reference ({len(shared_genes)} genes, {N_PCS} PCs)...")
        pca = PCA(n_components=N_PCS, random_state=RANDOM_STATE)
        Z_ref = pca.fit_transform(X_ref)
        print(f"  {pca.explained_variance_ratio_.sum():.1%} variance explained")
    else:
        print(f"Using raw normalized shared-transcript space ({len(shared_genes)} "
              "genes, no PCA)...")
        Z_ref = X_ref

    # Project all methods
    print(f"\nProjecting methods into reference {args.space} space...")
    projections: dict[str, np.ndarray] = {}
    for key, label in available:
        X_norm = normalize_log(adatas[label][:, shared_genes].X)
        projections[label] = pca.transform(X_norm) if args.space == "pca" else X_norm
        print(f"  {label}: done")

    # Annotate reference cell types
    print("\nAnnotating reference cell types...")
    ref_ct = score_and_assign(ref, set(ref.var_names))
    print(f"  Reference: {ref_ct.value_counts().to_dict()}")

    # Cell type centroid distances
    print("\nComputing cell-type centroid distances...")
    ct_rows = []
    for key, label in available:
        m_ct = score_and_assign(adatas[label], set(adatas[label].var_names))
        Z_m = projections[label]
        shared_cts = sorted(set(ref_ct.unique()) & set(m_ct.unique()))
        for ct in shared_cts:
            ref_mask = (ref_ct == ct).values
            m_mask = (m_ct == ct).values
            if ref_mask.sum() < 5 or m_mask.sum() < 5:
                continue
            dist = float(np.linalg.norm(
                Z_m[m_mask].mean(axis=0) - Z_ref[ref_mask].mean(axis=0)
            ))
            ct_rows.append({
                "method": label,
                "cell_type": ct,
                "n_ref": int(ref_mask.sum()),
                "n_method": int(m_mask.sum()),
                "distance": round(dist, 4),
            })

    ct_df = pd.DataFrame(ct_rows)
    ct_df.to_csv(TABLES / f"celltype_centroid_distance{suffix}.csv", index=False)
    print(f"Saved celltype_centroid_distance{suffix}.csv ({len(ct_df)} rows)")

    # Summary: mean distance per method
    summary_rows = []
    print(f"\n{'Method':<35} {'Mean':>6} {'Median':>8} {'Max':>6}")
    print("-" * 60)
    for key, label in available:
        sub = ct_df[ct_df["method"] == label]
        if sub.empty:
            continue
        row = {
            "method_key": key,
            "method_label": label,
            "mean_dist": round(float(sub["distance"].mean()), 4),
            "median_dist": round(float(sub["distance"].median()), 4),
            "max_dist": round(float(sub["distance"].max()), 4),
        }
        summary_rows.append(row)
        print(f"{label:<35} {row['mean_dist']:>6.2f} {row['median_dist']:>8.2f} {row['max_dist']:>6.2f}")

    pd.DataFrame(summary_rows).to_csv(
        TABLES / f"celltype_centroid_distance_summary{suffix}.csv", index=False
    )
    print(f"\nSaved celltype_centroid_distance_summary{suffix}.csv")
    print("Done.")


if __name__ == "__main__":
    main()
