# segmentation-benchmark

**A reproducible benchmark of cell-segmentation methods for Xenium spatial transcriptomics — 33 method variants, three independent reference anchors, one pipeline.**

![Cell type annotation across segmentation methods](results/figures/celltype_spatial_by_method.png)
*Luminal epithelial cells (pink) under three segmentation methods, same tissue.*

> **Question:** Which segmentation methods best preserve biological signal in spatial transcriptomics data — and can that be answered without treating any one reference as ground truth?

## Contents

- [What this is](#what-this-is)
- [Quickstart](#quickstart)
- [Pipeline](#pipeline)
- [Repo layout](#repo-layout)
- [Environment setup](#environment-setup-all-three-envs)
- [Running the pipeline](#running-the-pipeline)
- [Testing](#testing)
- [Results](#results)
- [Dataset](#dataset)

## What this is

A `snakemake` pipeline + `segbench` Python package that takes a raw Xenium FFPE bundle and a registered H&E image, runs it through 4 nuclear detectors × 5 expansion strategies plus 5 whole-cell neural-net methods (33 variants total), and scores every method against three independent references — the platform's own segmentation (10x native), real H&E tissue morphology, and matched scRNA-seq. See [Results](#results) below and [FULL_PROJECT.md](FULL_PROJECT.md) for the full writeup with every table and figure.

## Quickstart

The full pipeline needs three conda environments (see [Environment setup](#environment-setup-all-three-envs)), but if you just want to explore the already-computed results and regenerate figures/tables from checked-in `SpatialData`:

```bash
conda env create -f environment.yml && conda activate segan
snakemake -n                 # dry run — see the DAG
snakemake --cores 4 all_segan
```

## Pipeline

```text
segimg   raw Xenium bundle + H&E  →  per-method label masks     (PyTorch, Docker, Julia; heavy)
segcore  masks + transcripts      →  one SpatialData .zarr/method (light, no PyTorch/TF)
segan    SpatialData              →  comparison tables + figures  (scanpy/squidpy; no image libs)
```

Each stage gets its own conda env so the heavy image-processing toolchain never has to install alongside the lightweight analysis env. Stages only communicate through files under `data/` — nothing in `src/segbench/{segimg,segcore,segan}` imports across stage boundaries — which is what makes running each stage in a different env possible at all. (This repo started as three separate repos; see `docs/dataset.md` / `TEST.md` for that history.)

## Repo layout

```text
segmentation-benchmark/
├── environment.yml, environment.lock.yml   # segan env (scanpy, squidpy, spatialdata, scikit-learn, ...)
├── environment-segimg.yml                  # segimg env (PyTorch, Cellpose)
├── environment-segcore.yml                 # segcore env (light, no PyTorch/TensorFlow)
├── stardist-environment.yml, mesmer-environment.yml
├── Snakefile                # all three stages' rules, in one file (segimg -> segcore -> segan order)
├── configs/                 # Baysor *.toml configs
├── docs/dataset.md          # dataset description, ROI selection, format gotchas
├── reference_data/          # scRNA-seq companion (GSE243275), tracked in git
├── data -> ../data          # shared workspace data (raw bundle, masks, SpatialData .zarr), gitignored
├── src/segbench/
│   ├── segimg/               # image -> mask: io.py, segmentation/ (Cellpose/StarDist/Mesmer/Baysor wrappers)
│   ├── segcore/               # mask -> SpatialData: quantify.py, build.py
│   └── segan/
│       ├── constants.py     # method metadata, cell-type annotations, negative marker pairs
│       ├── load.py          # load_method()/method_exists() — reads data/spatialdata/<method>.zarr
│       ├── compare.py       # cross-method comparison metrics
│       ├── spatial.py       # spatial structure of disagreement
│       ├── style.py         # shared matplotlib theme
│       └── figure_qa.py     # pixel-heuristic figure QA (see TEST.md)
├── scripts/                 # CLI entry points, one per method family/analysis
├── results/{figures,tables}/
└── tests/                   # flat — conftest.py skips a file if its stage's dep isn't installed
```

## Environment setup (all three envs)

```bash
# segan (default/analysis env — comparison tables, figures)
conda env create -f environment.yml && conda activate segan

# segimg (image segmentation — CellPose, geometry, I/O, Baysor tiling)
conda env create -f environment-segimg.yml
conda env create -f stardist-environment.yml   # StarDist: separate env, TensorFlow-CPU conflicts with segimg's PyTorch
conda env create -f mesmer-environment.yml     # Mesmer whole-cell / in-process nuclear
docker pull vanvalenlab/deepcell-applications:latest   # Mesmer nuclear via Docker
juliaup add 1.10 && julia +1.10 -e 'using Pkg; Pkg.add(PackageSpec(url="https://github.com/kharchenkolab/Baysor.git", rev="v0.7.1")); Pkg.build("Baysor")'  # Baysor

# segcore (mask + transcript quantification — no PyTorch/TensorFlow)
conda env create -f environment-segcore.yml
```

## Running the pipeline

```bash
snakemake --cores 4              # everything, all three stages end to end
snakemake --cores 4 all_segimg   # just the segimg stage
snakemake --cores 4 all_segcore  # just the segcore stage
snakemake --cores 4 all_segan    # just the segan stage
snakemake -n                     # dry run
```

Two `segan`-stage rules, `local_morans` and `de_disagree`, write a dynamic per-method/per-matcher set of files with nothing fixed to declare in `rule all_segan`, so a full `snakemake --cores 4` won't trigger them automatically — run them by explicit rule name: `snakemake local_morans de_disagree`.

## Testing

`tests/` is flat but each stage needs its own env; `conftest.py` skips a test file if its stage's dependency isn't importable in the current env:

```bash
conda run -n segan python -m pytest
conda run -n segimg python -m pytest
conda run -n segcore python -m pytest
```

Use `python -m pytest`, not bare `pytest` — see [TEST.md](TEST.md) for the environment-resolution gotcha this works around, plus the rest of this repo's testing conventions.

## Results

Full tables and every figure: **[FULL_PROJECT.md](FULL_PROJECT.md)**. Headlines:

| Finding | Detail |
| --- | --- |
| Detection and expansion are separable | Mesmer gives the best nuclei under any expansion strategy (Voronoi M: ARI 0.686 vs. 10x native). 10x Ranger's 99% transcript capture comes from its proprietary expansion, not better nuclei. |
| Platform-agreement ≠ morphology-agreement | Voronoi methods best match 10x native (ARI 0.58–0.69); whole-cell NN methods best match H&E cytoplasm (ARI up to 0.807). 10x native itself scores only 0.590 against H&E — worse than 26 of 33 methods. |
| The three anchors mostly disagree | Spearman ρ(B1,B3) = 0.83, ρ(B1,B2) = 0.14, ρ(B2,B3) = 0.006. Platform-agreement and single-cell-fidelity move together; morphology is orthogonal to both. |
| Cross-lineage contamination varies ~8x | Reference-free marker-pair check: Cellpose cyto3 (DAPI-only) at 0.77% vs. Voronoi/10x-native-like methods at 4.5–6.5%. |
| Mesmer WC is a spatial outlier | Only 9.6% of T cells are CAF-marker-positive under Mesmer WC (DAPI+density) vs. 38–52% for every other method — and its residual violations aren't even near CAF boundaries. |

### Cross-benchmark summary

| Method | B1 ARI (10x native) | B2 ARI (H&E) | B3 dist. (scRNA-seq) | Neg. marker rate |
| --- | ---: | ---: | ---: | ---: |
| 10x native | 1.000 | 0.590 | 3.50 | 4.50% |
| Voronoi (M) | 0.686 | 0.605 | 3.48 | 5.48% |
| Watershed (10x) | 0.664 | 0.711 | 3.51 | 4.88% |
| Baysor (M prior 1.0) | 0.518 | 0.698 | 4.22 | 2.34% |
| Mesmer WC (DAPI+density) | 0.617 | 0.776 | 3.72 | 2.17% |
| Cellpose cyto3 (DAPI+density) | 0.569 | 0.807 | 3.87 | 1.84% |
| Cellpose cyto3 (DAPI) | 0.540 | 0.675 | 4.30 | 0.77% |

*B3: lower = better. Full 31-method table in [FULL_PROJECT.md](FULL_PROJECT.md).*

## Dataset

**Xenium FFPE Human Breast (Custom Add-on Panel)**, Janesick et al. 2023, *Nat Commun* ([dataset page](https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-with-custom-add-on-panel-1-standard)). 2mm × 2mm ROI, ~23,600 cells, ~3.4M transcripts, 380-gene panel. Matched scRNA-seq + Visium from the same tissue blocks: GEO [GSE243275](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243275). Full download/ROI-selection method and file-format gotchas: [docs/dataset.md](docs/dataset.md).
