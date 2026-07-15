"""segcore stage: masks + raw transcripts -> one SpatialData.zarr per method.

Everything here runs in a single light env (no PyTorch/TensorFlow — this
stage never runs a model, it only reads mask TIFFs the segimg stage already
produced and raw parquet tables). Inputs under data/processed/roi/masks_*.tif
come from rules/segimg.smk; this file does not reproduce them.

Run this stage alone:  snakemake --cores 4 all_segcore
"""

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
        "conda run -n segcore python scripts/quantify_nuclear_masks.py"

rule build_10x_native:
    input:
        f"{ROI}/cell_feature_matrix.h5ad", f"{ROI}/cells.parquet",
    output:
        f"{SD}/10x_native.zarr",
    shell:
        "conda run -n segcore python scripts/build_10x_spatialdata.py"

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
        "conda run -n segcore python scripts/quantify_wholecell_masks.py"

# ── Geometric expansion + watershed ──────────────────────────────────────

rule build_expanded_spatialdata:
    input:
        f"{ROI}/masks_{{detector}}_exp{{dist}}um.tif",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/{{detector}}_exp{{dist}}um.zarr",
    shell:
        "conda run -n segcore python scripts/build_expansion_spatialdata.py "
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
        "conda run -n segcore python scripts/build_expansion_spatialdata.py "
        "--variant watershed --detector {wildcards.detector}"

# ── Voronoi (pure point assignment, no mask) ─────────────────────────────

rule build_voronoi_spatialdata:
    input:
        f"{SD}/{{detector}}.zarr",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/voronoi_{{suffix}}.zarr",
    wildcard_constraints:
        suffix="mesmer|stardist|10x_ranger",
    params:
        detector=lambda w: w.suffix,
    shell:
        "conda run -n segcore python scripts/build_voronoi_spatialdata.py --detector {params.detector}"

rule build_voronoi_cellpose:
    input:
        f"{SD}/cellpose.zarr",
        f"{ROI}/transcripts_baysor.parquet",
    output:
        f"{SD}/voronoi.zarr",
    shell:
        "conda run -n segcore python scripts/build_voronoi_spatialdata.py --detector cellpose"

# ── Baysor (transcript-level, no pixel mask) ─────────────────────────────

rule build_baysor_plain:
    input:
        expand(f"{ROI}/baysor_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
    output:
        f"{SD}/baysor.zarr",
    shell:
        "conda run -n segcore python scripts/build_baysor_spatialdata.py --variant plain"

rule build_baysor_prior:
    input:
        expand(f"{ROI}/baysor_prior_tiles/{{tile}}/segmentation.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
    output:
        f"{SD}/baysor_prior.zarr",
    shell:
        "conda run -n segcore python scripts/build_baysor_spatialdata.py --variant prior"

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
        "conda run -n segcore python scripts/build_baysor_spatialdata.py "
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
        "conda run -n segcore python scripts/build_baysor_spatialdata.py "
        "--variant nuclear_prior --nuclear-prior-detector {wildcards.detector}"
