"""segimg stage: raw Xenium bundle + H&E -> per-method label masks.

Four toolchains, none of which Snakemake manages directly (see README) — every
rule below shells out to an existing wrapper script/binary exactly as it would
be run by hand, so Snakemake only supplies dependency tracking and
parallelism, not environment provisioning:
  - segimg  (conda run -n segimg ...): CellPose, geometry, I/O, most scripts
  - stardist (conda run -n stardist ...): StarDist, via stardist_run.py
  - Docker (vanvalenlab/deepcell-applications): Mesmer nuclear, via run_mesmer.sh
  - mesmer conda env (conda run -n mesmer ...): Mesmer whole-cell / in-process nuclear
  - Julia/juliaup: Baysor, via run_baysor.sh

Run this stage alone:     snakemake --cores 4 all_segimg
Run one target:           snakemake --cores 4 data/processed/roi/masks_stardist.tif
"""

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
        "conda run -n segimg python scripts/extract_roi.py"

rule rasterize_10x_ranger_mask:
    input:
        f"{ROI}/nucleus_boundaries.parquet", f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_10x_ranger.tif",
    shell:
        "conda run -n segimg python scripts/rasterize_10x_ranger_mask.py"

rule build_eosin_channel:
    input:
        f"{ROI}/he.tif", f"{ROI}/dapi.tif",
    output:
        f"{ROI}/eosin.tif", f"{ROI}/hematoxylin.tif",
    shell:
        "conda run -n segimg python scripts/build_eosin_channel.py"

rule build_density_heatmap:
    input:
        f"{ROI}/transcripts.parquet", f"{ROI}/dapi.tif",
    output:
        f"{ROI}/density_heatmap.tif",
    shell:
        "conda run -n segimg python scripts/build_density_heatmap.py"

# ── Nuclear detection (4 detectors) ─────────────────────────────────────

rule run_cellpose:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_cellpose.tif",
    shell:
        "conda run -n segimg python scripts/run_cellpose_roi.py"

rule run_stardist:
    input:
        f"{ROI}/dapi.tif",
    output:
        f"{ROI}/masks_stardist.tif",
    shell:
        # stardist_run.run_stardist() internally does `conda run -n stardist ...`
        "conda run -n segimg python scripts/run_stardist_roi.py"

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
        "conda run -n segimg python scripts/run_cellpose_cyto3.py {params.flag}"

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
        "conda run -n segimg python scripts/build_expanded_masks.py "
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
        "conda run -n segimg python scripts/run_watershed.py --detector {wildcards.detector}"

# ── Baysor (Julia, transcript-level, no pixel mask) ─────────────────────

rule tile_transcripts_plain:
    input:
        f"{ROI}/transcripts.parquet",
    output:
        expand(f"{ROI}/baysor_tiles/transcripts_{{tile}}.csv",
               tile=["x0_y0", "x1_y0", "x0_y1", "x1_y1"]),
        f"{ROI}/baysor_tiles/manifest.json",
    shell:
        "conda run -n segimg python scripts/tile_transcripts.py --variant plain"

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
        "conda run -n segimg python scripts/tile_transcripts.py --variant prior"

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
