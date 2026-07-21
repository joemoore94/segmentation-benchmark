"""Cross-method comparison anchored to either 10x native or H&E morphology.

Consolidates what were two scripts (run_comparison.py, hand-unrolled per
method; run_comparison_he_anchor.py, already loop-based) into one, adopting
the loop-based shape for both anchors - same output files/metrics, simpler
control flow. Two behaviors stay anchor-specific, exactly as before:

- Only --anchor 10x writes disagreement_table_10x_*/disagreement_spatial_10x_*
  (Hungarian + argmax cluster alignment) and cell_counts.csv/size_summary.csv.
- Only --anchor he writes comparison_he_anchor_summary.csv.

10x native is the platform's own reference segmentation, making it the most
defensible anchor for benchmarking other methods: the question becomes "how
closely does method X reproduce the platform's own cell calls?" H&E (Mesmer
WC DAPI+eosin) is the closest available proxy for true whole-cell morphology,
revealing which methods approximate real cell boundaries vs. which reproduce
10x native's DAPI-only expansion logic. See docs on why these disagree.

Usage::

    conda run -n segan python scripts/run_comparison.py --anchor 10x
    conda run -n segan python scripts/run_comparison.py --anchor he
    conda run -n segan python scripts/run_comparison.py --anchor 10x --methods mesmer
    conda run -n segan python scripts/run_comparison.py --anchor 10x --methods voronoi_mesmer
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
from anndata import AnnData

from segbench.segan.compare import (
    cell_count_summary,
    cell_type_agreement,
    cluster_cell_types,
    cluster_embedding,
    expression_correlation,
    match_cells_by_centroid,
    match_cluster_labels,
    match_cluster_labels_argmax,
    size_summary,
)
from segbench.segan.constants import METHOD_LABELS, TOTAL_TRANSCRIPTS_FULL_ROI
from segbench.segan.load import load_method, method_exists
from segbench.segan.spatial import disagreement_spatial_structure, disagreement_table

TABLES_DIR = Path("results/tables")
MAX_MATCH_DIST = 10.0

# --anchor 10x: 8 originally hand-unrolled "core" methods + 26 "optional" ones.
CORE_METHODS_10X = [
    "cellpose", "baysor", "stardist", "baysor_prior",
    "voronoi", "mesmer", "voronoi_mesmer", "voronoi_stardist",
]
OPTIONAL_METHODS_10X = [
    "baysor_prior_c05", "baysor_prior_c08", "baysor_prior_c10",
    "baysor_stardist_prior_c10", "baysor_mesmer_prior_c10", "baysor_10x_ranger_prior_c10",
    "voronoi_10x_ranger", "10x_ranger",
    "cellpose_exp10um", "cellpose_exp20um",
    "stardist_exp10um", "stardist_exp20um",
    "mesmer_exp10um", "mesmer_exp20um",
    "10x_ranger_exp10um", "10x_ranger_exp20um",
    "watershed_10x", "watershed_stardist", "watershed_mesmer",
    "cellpose_cyto3", "cellpose_cyto3_eosin", "cellpose_cyto3_density",
    "mesmer_wholecell_eosin", "mesmer_wholecell_density",
    "proseg",
]

# --anchor he: includes 10x_native as a regular comparison entry (it's not
# the anchor here); excludes mesmer_wholecell_eosin (that IS the anchor).
METHODS_HE = [
    "10x_native", "cellpose", "stardist", "mesmer", "10x_ranger",
    "voronoi", "voronoi_stardist", "voronoi_mesmer", "voronoi_10x_ranger",
    "baysor", "baysor_prior", "baysor_prior_c05", "baysor_prior_c08", "baysor_prior_c10",
    "baysor_stardist_prior_c10", "baysor_mesmer_prior_c10", "baysor_10x_ranger_prior_c10",
    "cellpose_exp10um", "cellpose_exp20um", "stardist_exp10um", "stardist_exp20um",
    "mesmer_exp10um", "mesmer_exp20um", "10x_ranger_exp10um", "10x_ranger_exp20um",
    "watershed_10x", "watershed_stardist", "watershed_mesmer",
    "cellpose_cyto3", "cellpose_cyto3_eosin", "cellpose_cyto3_density",
    "mesmer_wholecell_density",
    "proseg",
]

ANCHOR_KEY = {"10x": "10x_native", "he": "mesmer_wholecell_eosin"}
ANCHOR_EMBEDDING_NAME = {"10x": "10x_native", "he": "he_anchor"}
FILE_PREFIX = {"10x": "10x_", "he": "he_anchor_"}


def _save_disagreement(
    method_key: str,
    matches: pd.DataFrame,
    labels_anchor: pd.Series,
    labels_comp: pd.Series,
    adata_anchor: AnnData,
) -> None:
    """Save disagreement tables for both Hungarian and argmax cluster alignment."""
    for suffix, matcher_fn in [("", match_cluster_labels), ("_argmax", match_cluster_labels_argmax)]:
        labels_aligned = matcher_fn(labels_anchor, labels_comp, matches)
        dt = disagreement_table(matches, labels_anchor, labels_aligned, adata_anchor)
        dt.to_csv(TABLES_DIR / f"disagreement_table_10x_{method_key}{suffix}.csv", index=False)
        spatial = disagreement_spatial_structure(dt, n_perm=9999, seed=0)
        with open(TABLES_DIR / f"disagreement_spatial_10x_{method_key}{suffix}.json", "w") as f:
            json.dump(spatial, f, indent=2)
        tag = "hungarian" if not suffix else "argmax"
        print(f"  [{tag}] disagree={dt['disagree'].mean():.3f}  Moran's I={spatial.get('morans_i', 'N/A')}")


def main(anchor: str, methods_filter: list[str] | None) -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    anchor_key = ANCHOR_KEY[anchor]
    method_list = CORE_METHODS_10X + OPTIONAL_METHODS_10X if anchor == "10x" else METHODS_HE
    if methods_filter:
        method_list = [m for m in method_list if m in methods_filter]

    adata_anchor = load_method(anchor_key)
    anchor_label = METHOD_LABELS.get(anchor_key, anchor_key)
    print(f"Anchor ({anchor}): {anchor_label}  ({adata_anchor.n_obs} cells)")

    print(f"\n=== Clustering cell types ({anchor_label}, anchor) ===")
    labels_anchor = cluster_cell_types(adata_anchor, seed=0)
    print(f"{anchor_label}: {labels_anchor.nunique()} clusters")
    cluster_embedding(adata_anchor, seed=0).to_csv(
        TABLES_DIR / f"embedding_{ANCHOR_EMBEDDING_NAME[anchor]}.csv"
    )

    if anchor == "10x":
        # QC summary over every loaded adata - 10x-anchor-specific, unchanged.
        adatas = {anchor_key: adata_anchor}
        for m in method_list:
            if method_exists(m):
                adatas[m] = load_method(m)

        counts = cell_count_summary(adatas)
        counts["transcript_capture_rate"] = counts["total_transcripts"] / TOTAL_TRANSCRIPTS_FULL_ROI
        counts.to_csv(TABLES_DIR / "cell_counts.csv")
        print("\n=== Cell counts + QC (full 2mm x 2mm ROI) ===")
        print(counts)

        sizes = size_summary(adatas)
        sizes.to_csv(TABLES_DIR / "size_summary.csv")
        print("\n=== Size summary ===")
        print(sizes)

    prefix = FILE_PREFIX[anchor]
    summary_rows = []

    for method_key in method_list:
        if not method_exists(method_key):
            print(f"\n=== {METHOD_LABELS.get(method_key, method_key)}: skipped (not found) ===")
            continue

        label = METHOD_LABELS.get(method_key, method_key)
        adata_m = load_method(method_key)
        print(f"\n=== {anchor_label} vs. {label} ===")

        matches = match_cells_by_centroid(adata_anchor, adata_m, max_dist=MAX_MATCH_DIST)
        matches.to_csv(TABLES_DIR / f"matches_{prefix}{method_key}.csv", index=False)
        print(f"  {len(matches)} matched pairs")

        corr = expression_correlation(adata_anchor, adata_m, matches)
        corr.to_csv(TABLES_DIR / f"expression_correlation_{prefix}{method_key}.csv", index=False)
        median_corr = corr["correlation"].median()
        print(f"  median correlation: {median_corr:.3f}")

        labels_m = cluster_cell_types(adata_m, seed=0)
        print(f"  {labels_m.nunique()} clusters")
        cluster_embedding(adata_m, seed=0).to_csv(TABLES_DIR / f"embedding_{method_key}.csv")

        agreement = cell_type_agreement(labels_anchor, labels_m, matches)
        agreement["confusion"].to_csv(TABLES_DIR / f"cell_type_confusion_{prefix}{method_key}.csv")
        ari = agreement["ari"]
        n_matched = agreement["n_matched"]
        print(f"  ARI = {ari:.4f}, n_matched = {n_matched}")

        if anchor == "10x":
            _save_disagreement(method_key, matches, labels_anchor, labels_m, adata_anchor)
        else:
            summary_rows.append({
                "method": method_key,
                "label": label,
                "n_cells": adata_m.n_obs,
                "capture_pct": float(adata_m.X.sum()) / TOTAL_TRANSCRIPTS_FULL_ROI * 100,
                "n_matched": n_matched,
                "median_corr": median_corr,
                "ari": ari,
            })

    if anchor == "he" and summary_rows:
        summary = pd.DataFrame(summary_rows).sort_values("ari", ascending=False)
        summary.to_csv(TABLES_DIR / "comparison_he_anchor_summary.csv", index=False)
        print("\n=== H&E Anchor Summary (sorted by ARI) ===")
        print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--anchor", required=True, choices=["10x", "he"])
    parser.add_argument("--methods", nargs="+", default=None,
                         help="Restrict to these method keys (default: all methods for the chosen anchor)")
    args = parser.parse_args()
    main(args.anchor, args.methods)
