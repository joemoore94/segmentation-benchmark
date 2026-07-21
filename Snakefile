"""segmentation-benchmark: raw Xenium bundle + H&E -> masks -> SpatialData -> comparison tables + figures.

Three pipeline stages in one Snakefile. segimg/segcore/segan share one conda
env (`segan` -- PyTorch/Cellpose and scanpy/squidpy coexist fine). StarDist
and Mesmer share a second env (`mesmer` -- deepcell's TensorFlow 2.8 pin
satisfies StarDist too, verified by diffing StarDist's output mask against
its former standalone env, see TEST.md); every rule shells out to
`conda run -n <env> ...` itself, so it doesn't matter which env Snakemake
itself runs under:
  - segimg stage  (segan env, + mesmer/Docker/Julia):
    raw Xenium bundle + H&E -> per-method label masks
  - segcore stage (segan env):
    masks + raw transcripts -> one SpatialData .zarr per method
  - segan stage   (segan env):
    SpatialData -> comparison tables + figures

Run the whole pipeline end to end:  snakemake --cores 4
Run just one stage:                 snakemake --cores 4 all_segimg
                                     snakemake --cores 4 all_segcore
                                     snakemake --cores 4 all_segan
Run one target:                     snakemake --cores 4 data/processed/roi/masks_stardist.tif
Preview the DAG first:               snakemake -n
"""

# ══════════════════════════════════════════════════════════════════════════
# segimg stage: raw Xenium bundle + H&E -> per-method label masks
#
# Four toolchains, none of which Snakemake manages directly (see README) -# every rule below shells out to an existing wrapper script/binary exactly as
# it would be run by hand, so Snakemake only supplies dependency tracking and
# parallelism, not environment provisioning:
#   - segan env (conda run -n segan ...): CellPose, geometry, I/O, most scripts
#   - Docker (vanvalenlab/deepcell-applications): Mesmer nuclear, via run_mesmer.sh
#   - mesmer conda env (conda run -n mesmer ...): Mesmer whole-cell / in-process
#     nuclear, and StarDist (via stardist_run.py -- deepcell's TensorFlow pin
#     satisfies StarDist too, see TEST.md)
#   - Julia/juliaup: Baysor, via run_baysor.sh
# ══════════════════════════════════════════════════════════════════════════

ROI = "data/processed/roi"

DETECTOR_MASKS = {
    "cellpose": f"{ROI}/masks_cellpose.tif",
    "stardist": f"{ROI}/masks_stardist.tif",
    "mesmer": f"{ROI}/mesmer_out/mask.tif",
    "10x_ranger": f"{ROI}/masks_10x_ranger.tif",
}

rule all_segimg:
    input:
        list(DETECTOR_MASKS.values()),
        f"{ROI}/masks_cellpose_cyto3.tif",
        f"{ROI}/masks_cellpose_cyto3_eosin.tif",
        f"{ROI}/masks_cellpose_cyto3_density.tif",
        f"{ROI}/mesmer_wholecell_eosin/mask.tif",
        f"{ROI}/mesmer_wholecell_density/mask.tif",
        expand(f"{ROI}/masks_{{detector}}_exp{{dist}}um.tif",
               detector=["cellpose", "stardist", "mesmer", "10x_ranger"], dist=[10, 20]),
        expand(f"{ROI}/masks_watershed_{{detector}}.tif",
               detector=["10x_ranger", "stardist", "mesmer"]),
        expand(f"{ROI}/baysor_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        expand(f"{ROI}/baysor_prior_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        expand(f"{ROI}/baysor_prior_{{conf}}_tiles/{{tile}}/segmentation.csv",
               conf=["c05", "c08", "c10"], tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        expand(f"{ROI}/baysor_{{method}}_prior_c10_tiles/{{tile}}/segmentation.csv",
               method=["stardist", "mesmer"], tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),

# ── ROI extraction ──────────────────────────────────────────────────────

rule extract_roi:
    input:
        "data/raw/morphology_focus.ome.tif",
        "data/raw/he_image.ome.tif",
        "data/raw/transcripts.parquet",
    output:
        f"{ROI}/dapi.tif", f"{ROI}/he.tif", f"{ROI}/transcripts.parquet",
        f"{ROI}/cells.parquet", f"{ROI}/cell_boundaries.parquet",
        f"{ROI}/nucleus_boundaries.parquet", f"{ROI}/cell_feature_matrix.h5ad",
        f"{ROI}/roi_metadata.json",
    shell:
        "conda run -n segan python scripts/extract_roi.py"

rule rasterize_10x_ranger_mask:
    input:
        f"{ROI}/nucleus_boundaries.parquet", f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_10x_ranger.tif",
    shell:
        "conda run -n segan python scripts/rasterize_10x_ranger_mask.py"

rule build_eosin_channel:
    input:
        f"{ROI}/he.tif", f"{ROI}/dapi.tif",
    output:
        f"{ROI}/eosin.tif", f"{ROI}/hematoxylin.tif",
    shell:
        "conda run -n segan python scripts/build_eosin_channel.py"

rule build_density_heatmap:
    input:
        f"{ROI}/transcripts.parquet", f"{ROI}/dapi.tif",
    output:
        f"{ROI}/density_heatmap.tif",
    shell:
        "conda run -n segan python scripts/build_density_heatmap.py"

# ── Nuclear detection (4 detectors) ─────────────────────────────────────

rule run_cellpose:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_cellpose.tif",
    shell:
        "conda run -n segan python scripts/run_cellpose_roi.py"

rule run_stardist:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_stardist.tif",
    shell:
        # stardist_run.run_stardist() internally does `conda run -n mesmer ...`
        "conda run -n segan python scripts/run_stardist_roi.py"

rule run_mesmer_nuclear:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/mesmer_out/mask.tif",
    shell:
        "bash scripts/run_mesmer.sh data/processed/roi dapi.tif mesmer_out nuclear 0.2125"

# masks_10x_ranger.tif: see rasterize_10x_ranger_mask above

# ── Whole-cell NN methods (not factorial) ───────────────────────────────

rule run_cellpose_cyto3:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_cellpose_{{suffix}}.tif",
    wildcard_constraints:
        suffix="cyto3|cyto3_eosin|cyto3_density",
    params:
        flag=lambda w: {"cyto3": "--dapi-only", "cyto3_eosin": "--eosin",
                         "cyto3_density": "--density"}[w.suffix],
    shell:
        "conda run -n segan python scripts/run_cellpose_cyto3.py {params.flag}"

rule run_mesmer_wholecell:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/mesmer_wholecell_{{channel}}/mask.tif",
    wildcard_constraints:
        channel="eosin|density",
    shell:
        "conda run -n mesmer python scripts/run_mesmer_wholecell.py --{wildcards.channel}"

# ── Geometric expansion + watershed (mask-only; quantification is segcore's job) ──

rule build_expanded_mask:
    input:
        lambda w: DETECTOR_MASKS[w.detector],
    output:
        f"{ROI}/masks_{{detector}}_exp{{dist}}um.tif",
    shell:
        "conda run -n segan python scripts/build_expanded_masks.py "
        "--detector {wildcards.detector} --distance-um {wildcards.dist}"

rule run_watershed:
    input:
        seeds=lambda w: DETECTOR_MASKS[w.detector],
        dapi=f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_watershed_{{detector}}.tif",
    wildcard_constraints:
        detector="10x_ranger|stardist|mesmer",
    shell:
        "conda run -n segan python scripts/run_watershed.py --detector {wildcards.detector}"

# ── Baysor (Julia, transcript-level, no pixel mask) ─────────────────────

rule tile_transcripts_plain:
    input:
        f"{ROI}/transcripts.parquet",
    output:
        expand(f"{ROI}/baysor_tiles/transcripts_{{tile}}.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        f"{ROI}/baysor_tiles/manifest.json",
    shell:
        "conda run -n segan python scripts/tile_transcripts.py --variant plain"

rule run_baysor_tile:
    input:
        transcripts=f"{ROI}/baysor_tiles/transcripts_{{tile}}.csv",
        config="configs/baysor_config.toml",
    output:
        f"{ROI}/baysor_tiles/{{tile}}/segmentation.csv",
    wildcard_constraints:
        tile="x0_y0|x1_y0|x0_y1|x1_y1",
    shell:
        "bash scripts/run_baysor.sh {input.transcripts} {input.config} "
        "data/processed/roi/baysor_tiles/{wildcards.tile}"

# PSC=0.2 "prior" baseline tiles feed both rules below (run_baysor_conf_sensitivity
# copies its manifest/transcripts for the c05/c08/c10 sweep; the nuclear prior
# variants share the same PSC=1.0 config). Mirrors tile_transcripts_plain
# / run_baysor_tile above, just with --variant prior.

rule tile_transcripts_prior:
    input:
        f"{ROI}/transcripts.parquet",
    output:
        expand(f"{ROI}/baysor_prior_tiles/transcripts_{{tile}}.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        f"{ROI}/baysor_prior_tiles/manifest.json",
    shell:
        "conda run -n segan python scripts/tile_transcripts.py --variant prior"

rule run_baysor_prior_tile:
    input:
        transcripts=f"{ROI}/baysor_prior_tiles/transcripts_{{tile}}.csv",
        config="configs/baysor_prior_config.toml",
    output:
        f"{ROI}/baysor_prior_tiles/{{tile}}/segmentation.csv",
    wildcard_constraints:
        tile="x0_y0|x1_y0|x0_y1|x1_y1",
    shell:
        "bash scripts/run_baysor.sh {input.transcripts} {input.config} "
        "data/processed/roi/baysor_prior_tiles/{wildcards.tile} cellpose_prior"

rule run_baysor_conf_sensitivity:
    input:
        expand(f"{ROI}/baysor_prior_tiles/transcripts_{{tile}}.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        "configs/baysor_prior_config_c05.toml",
        "configs/baysor_prior_config_c08.toml",
        "configs/baysor_prior_config_c10.toml",
    output:
        expand(f"{ROI}/baysor_prior_{{conf}}_tiles/{{tile}}/segmentation.csv",
               conf=["c05", "c08", "c10"], tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
    shell:
        "bash scripts/run_baysor_conf_sensitivity.sh"

rule run_baysor_nuclear_priors:
    input:
        f"{ROI}/transcripts.parquet",
    output:
        expand(f"{ROI}/baysor_{{method}}_prior_c10_tiles/{{tile}}/segmentation.csv",
               method=["stardist", "mesmer"], tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
    shell:
        "bash scripts/run_baysor_nuclear_priors.sh"

# ══════════════════════════════════════════════════════════════════════════
# segcore stage: masks + raw transcripts -> one SpatialData.zarr per method
#
# Everything here runs in the shared segan env, but this stage itself never
# runs a model - it only reads mask TIFFs the segimg stage already produced
# and raw parquet tables.
# ══════════════════════════════════════════════════════════════════════════

SD = "data/spatialdata"

DETECTORS = ["cellpose", "stardist", "mesmer", "10x_ranger"]
EXP_DISTANCES = [10, 20]
WATERSHED_DETECTORS = ["10x_ranger", "stardist", "mesmer"]
WHOLECELL_METHODS = [
    "cellpose_cyto3", "cellpose_cyto3_eosin", "cellpose_cyto3_density",
    "mesmer_wholecell_eosin", "mesmer_wholecell_density",
]
VORONOI_DETECTORS = ["cellpose", "mesmer", "stardist", "10x_ranger"]

rule all_segcore:
    input:
        expand(f"{SD}/{{d}}.zarr", d=DETECTORS),
        f"{SD}/10x_native.zarr",
        expand(f"{SD}/{{m}}.zarr", m=WHOLECELL_METHODS),
        expand(f"{SD}/{{d}}_exp{{dist}}um.zarr", d=DETECTORS, dist=EXP_DISTANCES),
        expand(f"{SD}/watershed_{{d}}.zarr", d=WATERSHED_DETECTORS),
        f"{SD}/baysor.zarr",
        f"{SD}/baysor_prior.zarr",
        expand(f"{SD}/voronoi_{{suffix}}.zarr", suffix=["mesmer", "stardist", "10x_ranger"]),
        f"{SD}/voronoi.zarr",
        expand(f"{SD}/baysor_prior_{{conf}}.zarr", conf=["c05", "c08", "c10"]),
        expand(f"{SD}/baysor_{{detector}}_prior_c10.zarr", detector=["stardist", "mesmer"]),

# ── Nuclear-only (4 detectors, incl. new 10x Ranger) ────────────────────

rule quantify_nuclear_masks:
    input:
        f"{ROI}/masks_cellpose.tif", f"{ROI}/masks_stardist.tif",
        f"{ROI}/mesmer_out/mask.tif", f"{ROI}/masks_10x_ranger.tif",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        expand(f"{SD}/{{d}}.zarr", d=DETECTORS),
    shell:
        "conda run -n segan python scripts/quantify_nuclear_masks.py"

rule build_10x_native:
    input:
        f"{ROI}/cell_feature_matrix.h5ad", f"{ROI}/cells.parquet",
    output:
        f"{SD}/10x_native.zarr",
    shell:
        "conda run -n segan python scripts/build_10x_spatialdata.py"

# ── Whole-cell NN ────────────────────────────────────────────────────────

rule quantify_wholecell_masks:
    input:
        f"{ROI}/masks_cellpose_cyto3.tif",
        f"{ROI}/masks_cellpose_cyto3_eosin.tif",
        f"{ROI}/masks_cellpose_cyto3_density.tif",
        f"{ROI}/mesmer_wholecell_eosin/mask.tif",
        f"{ROI}/mesmer_wholecell_density/mask.tif",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        expand(f"{SD}/{{m}}.zarr", m=WHOLECELL_METHODS),
    shell:
        "conda run -n segan python scripts/quantify_wholecell_masks.py"

# ── Geometric expansion + watershed ──────────────────────────────────────

rule build_expanded_spatialdata:
    input:
        f"{ROI}/masks_{{detector}}_exp{{dist}}um.tif",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/{{detector}}_exp{{dist}}um.zarr",
    shell:
        "conda run -n segan python scripts/build_expansion_spatialdata.py "
        "--variant expanded --detector {wildcards.detector} --distance-um {wildcards.dist}"

rule build_watershed_spatialdata:
    input:
        f"{ROI}/masks_watershed_{{detector}}.tif",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/watershed_{{detector}}.zarr",
    wildcard_constraints:
        detector="10x_ranger|stardist|mesmer",
    shell:
        "conda run -n segan python scripts/build_expansion_spatialdata.py "
        "--variant watershed --detector {wildcards.detector}"

# ── Voronoi (pure point assignment, no mask) ─────────────────────────────

rule build_voronoi_spatialdata:
    input:
        f"{SD}/{{suffix}}.zarr",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/voronoi_{{suffix}}.zarr",
    wildcard_constraints:
        suffix="mesmer|stardist|10x_ranger",
    shell:
        "conda run -n segan python scripts/build_voronoi_spatialdata.py --detector {wildcards.suffix}"

rule build_voronoi_cellpose:
    input:
        f"{SD}/cellpose.zarr",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/voronoi.zarr",
    shell:
        "conda run -n segan python scripts/build_voronoi_spatialdata.py --detector cellpose"

# ── Baysor (transcript-level, no pixel mask) ─────────────────────────────

rule build_baysor_plain:
    input:
        expand(f"{ROI}/baysor_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
    output:
        f"{SD}/baysor.zarr",
    shell:
        "conda run -n segan python scripts/build_baysor_spatialdata.py --variant plain"

rule build_baysor_prior:
    input:
        expand(f"{ROI}/baysor_prior_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
    output:
        f"{SD}/baysor_prior.zarr",
    shell:
        "conda run -n segan python scripts/build_baysor_spatialdata.py --variant prior"

# ── Baysor confidence-sweep + nuclear-prior variants ──────────────────────

rule build_baysor_conf:
    input:
        expand(f"{ROI}/baysor_prior_{{conf}}_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"], allow_missing=True),
    output:
        f"{SD}/baysor_prior_{{conf}}.zarr",
    wildcard_constraints:
        conf="c05|c08|c10",
    params:
        confidence=lambda w: {"c05": "0.5", "c08": "0.8", "c10": "1.0"}[w.conf],
    shell:
        "conda run -n segan python scripts/build_baysor_spatialdata.py "
        "--variant conf --confidence {params.confidence}"

rule build_baysor_nuclear_prior:
    input:
        expand(f"{ROI}/baysor_{{detector}}_prior_c10_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"], allow_missing=True),
    output:
        f"{SD}/baysor_{{detector}}_prior_c10.zarr",
    wildcard_constraints:
        detector="stardist|mesmer",
    shell:
        "conda run -n segan python scripts/build_baysor_spatialdata.py "
        "--variant nuclear_prior --nuclear-prior-detector {wildcards.detector}"

# ══════════════════════════════════════════════════════════════════════════
# segan stage: SpatialData in -> comparison tables + figures out
#
# Everything here runs in the shared segan env, but this stage itself does
# no image processing - it never opens a TIFF, only SpatialData/scanpy.
# ══════════════════════════════════════════════════════════════════════════

TABLES = "results/tables"
FIGURES = "results/figures"

rule all_segan:
    input:
        f"{TABLES}/cell_counts.csv",
        f"{TABLES}/comparison_he_anchor_summary.csv",
        f"{TABLES}/celltype_centroid_distance.csv",
        f"{FIGURES}/celltype_spatial_by_method.png",
        f"{FIGURES}/negative_marker.png",
        f"{FIGURES}/negative_marker_pairs.png",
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
        f"{FIGURES}/synthesis_rank_bump.png",
        f"{FIGURES}/synthesis_b2_b3_scatter.png",
        f"{FIGURES}/synthesis_factorial_heatmap.png",
        f"{FIGURES}/synthesis_cross_benchmark_heatmap.png",
        # local_morans and de_disagree write a dynamic per-method/per-matcher
        # file set with no fixed name to declare here - run them by rule name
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

# ── Stage 13: B3 (scRNA-seq) anchor - different shape, not folded into --anchor ──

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
        f"{FIGURES}/negative_marker_pairs.png",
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

rule make_synthesis_data:
    input:
        f"{TABLES}/comparison_he_anchor_summary.csv",
        f"{TABLES}/celltype_centroid_distance_summary.csv",
        f"{TABLES}/negative_marker_summary.csv",
    output:
        f"{TABLES}/cross_benchmark_synthesis.csv",
    shell:
        "conda run -n segan python scripts/make_synthesis_data.py"

rule make_synthesis_figures:
    input:
        f"{TABLES}/cross_benchmark_synthesis.csv",
    output:
        f"{FIGURES}/synthesis_rank_bump.png",
        f"{FIGURES}/synthesis_b2_b3_scatter.png",
        f"{FIGURES}/synthesis_factorial_heatmap.png",
        f"{FIGURES}/synthesis_cross_benchmark_heatmap.png",
    shell:
        "conda run -n segan python scripts/make_synthesis_figures.py"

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

# ══════════════════════════════════════════════════════════════════════════
# Root target: the whole pipeline end to end
# ══════════════════════════════════════════════════════════════════════════

rule all:
    input:
        rules.all_segimg.input,
        rules.all_segcore.input,
        rules.all_segan.input,
