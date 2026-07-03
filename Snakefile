"""spatial-segmentation-analysis: SpatialData in -> comparison tables + figures + PDF report out.

Everything here runs in one lightweight scanpy/squidpy env (no image
processing, no PyTorch/TensorFlow — this repo never opens a TIFF). Inputs
under data/spatialdata/*.zarr come from the sibling spatial-segmentation-core
repo; this Snakefile does not reproduce them.

Run everything this repo covers:  snakemake --cores 4
Preview the DAG first:            snakemake -n
"""

TABLES = "results/tables"
FIGURES = "results/figures"

rule all:
    input:
        f"{TABLES}/cell_counts.csv",
        f"{TABLES}/comparison_he_anchor_summary.csv",
        f"{TABLES}/celltype_centroid_distance.csv",
        f"{FIGURES}/celltype_spatial_by_method.png",
        f"{FIGURES}/negative_marker.png",
        f"{FIGURES}/cross_lineage_bleed.png",
        "segmentation_benchmark_complete_results.pdf",

# ── Stage 6: cross-method comparison (B1/B2 anchors) ─────────────────────

rule compare_10x_anchor:
    output:
        f"{TABLES}/cell_counts.csv",
        f"{TABLES}/size_summary.csv",
        f"{TABLES}/embedding_10x_native.csv",
    shell:
        "conda run -n segan python scripts/run_comparison.py --anchor 10x"

rule compare_he_anchor:
    output:
        f"{TABLES}/comparison_he_anchor_summary.csv",
    shell:
        "conda run -n segan python scripts/run_comparison.py --anchor he"

# ── Stage 13: B3 (scRNA-seq) anchor — different shape, not folded into --anchor ──

rule reference_projection:
    input:
        "reference_data/scrna_3p_filtered_feature_bc_matrix.h5",
    output:
        f"{FIGURES}/ref_projection_umap.png",
    shell:
        "conda run -n segan python scripts/run_reference_projection.py"

rule celltype_centroid_distances:
    input:
        "reference_data/scrna_3p_filtered_feature_bc_matrix.h5",
    output:
        f"{TABLES}/celltype_centroid_distance.csv",
    shell:
        "conda run -n segan python scripts/compute_celltype_centroid_distances.py"

# ── Stages 8-9: annotation + cell type spatial maps ───────────────────────

rule annotate_cell_types:
    output:
        f"{TABLES}/cell_type_scores.csv",
    shell:
        "conda run -n segan python scripts/annotate_cell_types.py"

rule celltype_spatial:
    shell:
        "conda run -n segan python scripts/make_celltype_spatial.py"

# ── Stage 16: reference-free biology-grounded quality metrics ────────────

rule negative_marker:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{FIGURES}/negative_marker.png",
    shell:
        "conda run -n segan python scripts/run_negative_marker.py"

rule cross_lineage_bleed:
    shell:
        "conda run -n segan python scripts/run_cross_lineage_bleed.py"

# ── Report assembly ────────────────────────────────────────────────────

rule make_figures:
    input:
        f"{TABLES}/cell_counts.csv",
    shell:
        "conda run -n segan python scripts/make_figures.py"

rule make_pdf_report:
    input:
        f"{FIGURES}/negative_marker.png",
        f"{FIGURES}/cross_lineage_bleed.png",
    output:
        "segmentation_benchmark_complete_results.pdf",
    shell:
        "conda run -n segan python scripts/make_pdf_report.py"

# Stages 7, 10, 11-12, 14-15 (resolution sensitivity, spatial disagreement,
# sensitivity/drivers, pairwise consensus/marker recovery) aren't yet wired
# in as Snakemake rules — run run_resolution_sensitivity.py,
# run_local_morans.py, run_density_disagreement.py, run_cell_size_disagreement.py,
# run_de_disagree.py, run_manifold_distortion.py, run_convergence.py,
# run_pairwise_consensus.py, run_marker_recovery.py, run_pseudobulk_correlation.py,
# compute_many_to_one.py, annotate_clusters.py, make_agreement_explainer.py,
# make_cluster_comparison.py directly for now.
