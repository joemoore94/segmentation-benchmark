"""segmentation-benchmark: raw Xenium bundle + H&E -> masks -> SpatialData -> comparison tables + figures.

Three pipeline stages, each in its own included rules file and its own conda
env (every rule shells out to `conda run -n <env> ...` itself, so it doesn't
matter which env Snakemake itself runs under):
  - rules/segimg.smk   (segimg env, + stardist/mesmer/Docker/Julia):
    raw Xenium bundle + H&E -> per-method label masks
  - rules/segcore.smk  (segcore env, no PyTorch/TensorFlow):
    masks + raw transcripts -> one SpatialData .zarr per method
  - rules/segan.smk    (segan env, scanpy/squidpy):
    SpatialData -> comparison tables + figures

Run the whole pipeline end to end:  snakemake --cores 4
Run just one stage:                 snakemake --cores 4 all_segimg
                                     snakemake --cores 4 all_segcore
                                     snakemake --cores 4 all_segan
Run one target:                     snakemake --cores 4 data/processed/roi/masks_stardist.tif
Preview the DAG first:               snakemake -n
"""

include: "rules/segimg.smk"
include: "rules/segcore.smk"
include: "rules/segan.smk"

rule all:
    input:
        rules.all_segimg.input,
        rules.all_segcore.input,
        rules.all_segan.input,
