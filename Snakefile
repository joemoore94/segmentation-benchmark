"""spatial-segmentation-analysis: SpatialData in -> comparison tables + figures out.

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
        f"{FIGURES}/negative_marker_calibrated.png",
        f"{FIGURES}/cross_lineage_bleed.png",
        f"{TABLES}/cluster3_stromal_test.csv",
        f"{TABLES}/cluster3_caf_proximity.csv",
        f"{TABLES}/resolution_sensitivity.csv",
        f"{FIGURES}/cell_size_disagreement.png",
        f"{TABLES}/density_disagreement_summary.csv",
        f"{FIGURES}/manifold_distortion.png",
        f"{TABLES}/convergence_ari.csv",
        f"{TABLES}/pairwise_ari.csv",
        f"{FIGURES}/marker_recovery.png",
        f"{TABLES}/pseudobulk_correlation.csv",
        f"{TABLES}/many_to_one_accuracy.csv",
        f"{TABLES}/cluster_annotations.csv",
        f"{FIGURES}/agreement_explainer.png",
        f"{FIGURES}/clustering_agreement.png",
        f"{FIGURES}/lum_ep_subtypes/lum_ep_resolution_sweep.png",
        f"{FIGURES}/lum_ep_subtypes/lum_ep_resolution_sweep_baysor.png",
        # local_morans and de_disagree write a dynamic per-method/per-matcher
        # file set with no fixed name to declare here — run them by rule name
        # directly: `snakemake local_morans de_disagree`.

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

rule lum_ep_subtypes_10x:
    output:
        f"{FIGURES}/lum_ep_subtypes/lum_ep_resolution_sweep.png",
        f"{FIGURES}/lum_ep_subtypes/lum_ep_umap_context.png",
        f"{TABLES}/lum_ep_resolution_sweep_10x.csv",
    shell:
        "conda run -n segan python scripts/lum_ep_subtype_analysis.py --method 10x_native"

rule lum_ep_subtypes_baysor:
    output:
        f"{FIGURES}/lum_ep_subtypes/lum_ep_resolution_sweep_baysor.png",
        f"{FIGURES}/lum_ep_subtypes/lum_ep_umap_context_baysor.png",
        f"{TABLES}/lum_ep_resolution_sweep_baysor.csv",
    shell:
        "conda run -n segan python scripts/lum_ep_subtype_analysis.py --method baysor"

# ── Stage 16: reference-free biology-grounded quality metrics ────────────

rule negative_marker:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{FIGURES}/negative_marker.png",
        f"{FIGURES}/negative_marker_calibrated.png",
        f"{TABLES}/negative_marker_calibrated_thresholds.csv",
    shell:
        "conda run -n segan python scripts/run_negative_marker.py"

rule cross_lineage_bleed:
    shell:
        "conda run -n segan python scripts/run_cross_lineage_bleed.py"

rule cluster3_spatial:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{TABLES}/cluster3_stromal_test.csv",
        f"{TABLES}/cluster3_caf_proximity.csv",
        f"{FIGURES}/cluster3_stromal_ratio.png",
        f"{FIGURES}/cluster3_caf_proximity.png",
    shell:
        "conda run -n segan python scripts/run_cluster3_spatial.py"

# ── Figure assembly ────────────────────────────────────────────────────

rule make_figures:
    input:
        f"{TABLES}/cell_counts.csv",
    shell:
        "conda run -n segan python scripts/make_figures.py"

# ── Stage 7: resolution sensitivity ───────────────────────────────────────

rule resolution_sensitivity:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{TABLES}/resolution_sensitivity.csv",
        f"{FIGURES}/resolution_sensitivity_hungarian.png",
        f"{FIGURES}/resolution_sensitivity_argmax.png",
    shell:
        "conda run -n segan python scripts/run_resolution_sensitivity.py"

# ── Stage 10: spatial disagreement ────────────────────────────────────────

rule local_morans:
    input:
        f"{TABLES}/cell_counts.csv",
    shell:
        "conda run -n segan python scripts/run_local_morans.py"

rule density_disagreement:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{TABLES}/10x_log_density.csv",
        f"{TABLES}/density_disagreement_summary.csv",
        f"{TABLES}/density_disagreement_summary_argmax.csv",
    shell:
        "conda run -n segan python scripts/run_density_disagreement.py"

rule cell_size_disagreement:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{FIGURES}/cell_size_disagreement.png",
        f"{FIGURES}/cell_size_disagreement_argmax.png",
    shell:
        "conda run -n segan python scripts/run_cell_size_disagreement.py"

rule de_disagree:
    input:
        f"{TABLES}/cell_counts.csv",
    shell:
        "conda run -n segan python scripts/run_de_disagree.py"

# ── Stages 11-12: sensitivity/drivers (B3 manifold + convergence) ─────────

rule manifold_distortion:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{FIGURES}/manifold_shared_umap.png",
        f"{FIGURES}/manifold_distortion.png",
    shell:
        "conda run -n segan python scripts/run_manifold_distortion.py"

rule convergence:
    input:
        "reference_data/scrna_3p_filtered_feature_bc_matrix.h5",
    output:
        f"{TABLES}/convergence_ari.csv",
        f"{FIGURES}/convergence_delta_ari.png",
    shell:
        "conda run -n segan python scripts/run_convergence.py"

# ── Stages 14-15: pairwise consensus, marker recovery, pseudobulk ─────────

rule pairwise_consensus:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{TABLES}/pairwise_ari.csv",
        f"{FIGURES}/pairwise_consensus.png",
    shell:
        "conda run -n segan python scripts/run_pairwise_consensus.py"

rule marker_recovery:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{FIGURES}/marker_recovery.png",
    shell:
        "conda run -n segan python scripts/run_marker_recovery.py"

rule pseudobulk_correlation:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{TABLES}/pseudobulk_correlation.csv",
        f"{FIGURES}/pseudobulk_correlation.png",
        f"{TABLES}/pseudobulk_by_cluster.csv",
        f"{FIGURES}/pseudobulk_by_cluster.png",
    shell:
        "conda run -n segan python scripts/run_pseudobulk_correlation.py"

rule many_to_one:
    input:
        f"{TABLES}/cell_counts.csv",
    output:
        f"{TABLES}/many_to_one_accuracy.csv",
    shell:
        "conda run -n segan python scripts/compute_many_to_one.py"

# ── Cluster annotation + explainer figures ────────────────────────────────

rule annotate_clusters:
    output:
        f"{TABLES}/cluster_annotations.csv",
        f"{FIGURES}/umap_annotated.png",
        f"{TABLES}/celltype_disagreement.csv",
        f"{TABLES}/celltype_disagreement_argmax.csv",
        f"{FIGURES}/celltype_disagreement.png",
    shell:
        "conda run -n segan python scripts/annotate_clusters.py"

rule agreement_explainer:
    input:
        f"{TABLES}/celltype_disagreement.csv",
        f"{TABLES}/celltype_disagreement_argmax.csv",
    output:
        f"{FIGURES}/agreement_explainer.png",
        f"{FIGURES}/agreement_explainer_argmax.png",
    shell:
        "conda run -n segan python scripts/make_agreement_explainer.py"

rule cluster_comparison:
    input:
        f"{TABLES}/pairwise_ari.csv",
    output:
        f"{FIGURES}/clustering_agreement.png",
    shell:
        "conda run -n segan python scripts/make_cluster_comparison.py"
