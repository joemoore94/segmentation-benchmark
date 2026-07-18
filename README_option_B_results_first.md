# Segmentation Benchmarking on Xenium Spatial Transcriptomics

In order to better understand and evaluate segmentation methods, several methods and their variants have been chosen and compared. On the same 2mm × 2mm Xenium breast tissue, 33 method variants report anywhere from 11% to 40% of cells as luminal epithelial and differ five-fold in how often transcripts from one cell type bleed into neighboring cells. This benchmark tests all 33 methods against three independent reference standards (the platform's own segmentation, H&E tissue morphology, and matched single-cell RNA-seq) and finds that each standard rewards a substantially different set of methods.

**Question:** Which segmentation methods best preserve biological signal in spatial transcriptomics data?

![Cell type annotation across segmentation methods](results/figures/celltype_spatial_by_method.png)
*Luminal epithelial cells (pink) under three methods. The ductal clusters visible in the left two panels dissolve under Baysor without a prior (right).*

For complete analysis and extended results tables, see [FULL_PROJECT.md](FULL_PROJECT.md).

## Table of contents

- [Evaluation framework](#evaluation-framework)
- [Dataset](#dataset)
- [Methods tested](#methods-tested-33-total)
- [Results](#results)
- [Cross-benchmark summary](#cross-benchmark-summary)
- [Pipeline stages](#pipeline-stages)
- [Repo layout](#repo-layout)
- [Environment setup](#environment-setup)
- [Running](#running)

---

## Evaluation framework

The evaluation has two parts. The first is a **factorial design**: each method is split into a nuclear detection step and a cell expansion step so the two can be measured independently. Four nuclear detectors (CellPose, StarDist, Mesmer, 10x Ranger) are paired with five expansion strategies (geometric 10/20µm, Voronoi, watershed, Baysor PSC sweep). Whole-cell NN methods (Cellpose cyto3, Mesmer WC) are tested separately.

The second is a **three-anchor benchmark**:

| Anchor | Information source | Strength | Blind spot |
| --- | --- | --- | --- |
| **B1: 10x native** | Proprietary DAPI-based algorithm | Practical standard; what most users see | Black-box expansion; biases invisible to B1 |
| **B2: H&E morphology** | DAPI + eosin whole-cell segmentation (Mesmer WC) | Real cytoplasm boundaries from tissue | Pre-IF registration artifacts; z-overlap |
| **B3: scRNA-seq reference** | Dissociated single-cell data, GSE243275 | True single-cell expression profiles | Dissociation bias; no spatial context |

When the three anchors agree, confidence is high. When they disagree, the disagreement pattern shows what each anchor is actually measuring. A method that scores well on B1 but poorly on B2 is reproducing the platform's DAPI-expansion logic, not tissue morphology.

## Dataset

**Xenium FFPE Human Breast (Custom Add-on Panel)**, Janesick et al. 2023 ([dataset page](https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-with-custom-add-on-panel-1-standard)). Invasive ductal carcinoma; 2mm × 2mm ROI (~23,600 cells, ~3.4M transcripts, 380-gene panel). Registered H&E image provides hematoxylin (DAPI surrogate, r = 0.896) and eosin (cytoplasm signal) channels via `skimage.color.rgb2hed()`. Matched scRNA-seq + Visium from the same tissue blocks: GEO [GSE243275](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243275). Full ROI-selection method and file-format gotchas: [docs/dataset.md](docs/dataset.md).

## Methods tested (33 total)

| Family | n | Variants |
| --- | ---: | --- |
| 10x native | 1 | Platform reference segmentation (also evaluated as a test method) |
| Nuclear-only | 4 | CellPose, StarDist, Mesmer, 10x Ranger |
| Voronoi | 4 | CP / SD / M / 10x Ranger seeds |
| Geometric 10µm | 4 | CP / SD / M / 10x Ranger |
| Geometric 20µm | 4 | CP / SD / M / 10x Ranger |
| Watershed | 3 | 10x / SD / M seeds, DAPI gradient |
| Baysor, no prior | 1 | No nuclear seeds (PSC = 0) |
| Baysor, CP seeds (PSC sweep) | 4 | CP prior at PSC 0.2 / 0.5 / 0.8 / 1.0 |
| Baysor, PSC 1.0 (other seeds) | 3 | SD / M / 10x Ranger seeds at PSC 1.0 only |
| Cellpose cyto3 | 3 | DAPI / DAPI+eosin / DAPI+density |
| Mesmer WC | 2 | DAPI+eosin / DAPI+density |

Nuclear-only methods capture 35–52% of transcripts and are excluded from downstream figures past the recovery section.

## Results

### Detection and expansion are separable

Mesmer produces the best nuclear detections regardless of expansion strategy (Voronoi M: ARI 0.686 vs. 10x native; Baysor M prior: ARI 0.518). 10x Ranger (purpose-built for Xenium) matches CellPose and StarDist on nuclear quality alone; its 99% transcript capture in the 10x native output comes from its proprietary expansion, not from larger nuclei. For Baysor, PSC acts as a threshold rather than a gradient: below PSC 0.2, cell counts, ARI, and violation rates track the no-prior baseline; at PSC 0.8+, cell counts jump to ~30,000 and Moran's I rises from 0.036 to 0.219, converting spatially diffuse disagreement into structured disagreement at tissue boundaries.

### Platform compatibility and boundary quality are opposed

Voronoi methods reproduce 10x native cell-type composition within 1–3 percentage points and reach ARI 0.58–0.69 against B1. Against the H&E anchor (B2), the ranking reverses: Cellpose cyto3 DAPI+density reaches ARI 0.807 and Mesmer WC density 0.776, while 10x native scores only 0.590 — lower than 26 of 33 tested methods. Methods with a positive B2-vs-B1 delta (whole-cell NN, Baysor prior, StarDist-seeded expansion) track morphology; methods with a negative delta (Voronoi CP, Voronoi M, geometric with 10x Ranger) track the platform standard instead.

Spearman rank correlations across 28 non-anchor methods: B1 vs. B3 ρ = 0.832 (p < 0.0001), B1 vs. B2 ρ = 0.139 (p = 0.49), B2 vs. B3 ρ = 0.006 (p = 0.98). B1 and B3 are largely redundant — both reward high transcript capture. B2 is orthogonal to both.

### A reference-free quality axis

Eleven Tier 1 marker pairs (e.g., CD3E + GATA3, MS4A1 + KRT14) define biologically impossible co-expression events — a segmentation-error signal that needs no anchor at all. Cellpose cyto3 DAPI achieves the lowest violation rate (0.77%), three to eight times lower than any Voronoi or geometric method. Voronoi methods and 10x native cluster at 4.49–6.45%; Baysor PSC ≥ 0.8 falls at 2.17–2.34%. High B1 ARI is weakly *negatively* correlated with low violation rate — methods that best reproduce 10x native clustering tend to have more cross-lineage contamination, because both reflect the same boundary-placement choices.

![Negative marker analysis: biology-grounded segmentation quality](results/figures/negative_marker.png)

### Cross-lineage bleed

Under every centroid-based and gradient method (including 10x native), 38–52% of T cells score above a high-bleed threshold for CAF markers. Mesmer WC density is the exception: only 9.6% of its T cells are high-bleed, and those cells aren't even adjacent to CAF boundaries — the residual error isn't a proximity artifact. This four-to-five-fold reduction over every other method is the largest spatial signal in the benchmark.

![T cells expressing CAF markers: spatial distribution across methods](results/figures/cross_lineage_bleed.png)

## Cross-benchmark summary

| Method | B1 ARI | B2 ARI | B3 dist. | Neg. rate |
| --- | ---: | ---: | ---: | ---: |
| **10x native** | 1.000 | 0.590 | 3.50 | 4.50% |
| Voronoi (M) | 0.686 | 0.605 | 3.48 | 5.48% |
| Expansion 20µm (10x) | 0.710 | 0.590 | 3.50 | 4.53% |
| Watershed (10x) | 0.664 | 0.711 | 3.51 | 4.88% |
| Baysor (M prior 1.0) | 0.518 | 0.698 | 4.22 | 2.34% |
| Baysor (CP prior 1.0) | 0.501 | 0.654 | 4.28 | 2.17% |
| Mesmer WC (DAPI+density) | 0.617 | 0.776 | 3.72 | 2.17% |
| Cellpose cyto3 (DAPI+density) | 0.569 | 0.807 | 3.87 | 1.84% |
| Cellpose cyto3 (DAPI) | 0.540 | 0.675 | 4.30 | 0.77% |

*B3: lower = better (cell-type centroid distance to scRNA-seq reference). Full 31-method table in [FULL_PROJECT.md](FULL_PROJECT.md).*

## Pipeline stages

One repo, one Python package (`segbench`), one `Snakefile`, three pipeline stages — each still with its own conda env so the heavy image-processing toolchain never has to install into the lightweight analysis env or vice versa (originally three separate repos, recombined here — see `docs/dataset.md`/`TEST.md` for the history):

- **segimg** (`src/segbench/segimg/`, `environment-segimg.yml` + `stardist-environment.yml` + `mesmer-environment.yml`) — raw Xenium bundle + H&E in, per-method label masks out. Owns the heavy multi-toolchain environment (conda + Docker + a separate TensorFlow env + Julia).
- **segcore** (`src/segbench/segcore/`, `environment-segcore.yml`) — masks + raw transcripts in, one frozen `SpatialData` `.zarr` object per method out. No PyTorch/TensorFlow.
- **segan** (`src/segbench/segan/`, `environment.yml`) — `SpatialData` in, comparison tables + figures out. The lightest of the three envs: no image-processing library at all.

Nothing in `src/` imports across stages (`segimg`/`segcore`/`segan` never import from each other) — the three stages only communicate through files under `data/`, which is what makes running them in three different conda envs possible at all.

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
├── reference_data/          # scRNA-seq companion (GSE243275), tracked in git — small and needed for the B3 anchor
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
    ├── conftest.py
    └── test_code_hygiene.py, test_io.py, test_build.py, test_compare.py, ...
```

## Environment setup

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

## Running

```bash
snakemake --cores 4              # everything, all three stages end to end
snakemake --cores 4 all_segimg   # just the segimg stage
snakemake --cores 4 all_segcore  # just the segcore stage
snakemake --cores 4 all_segan    # just the segan stage
snakemake -n                     # dry run
```

Two `segan`-stage rules, `local_morans` and `de_disagree`, write a dynamic per-method/per-matcher set of files with nothing fixed to declare in `rule all_segan`, so a full `snakemake --cores 4` won't trigger them automatically — run them by explicit rule name instead: `snakemake local_morans de_disagree`. Every other stage (resolution sensitivity, the rest of spatial disagreement, sensitivity/drivers, pairwise consensus/marker recovery) is already wired into `rule all`.
