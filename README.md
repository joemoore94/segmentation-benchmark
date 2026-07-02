# Segmentation Benchmarking on Xenium Spatial Transcriptomics

Most spatial transcriptomics workflows treat cell segmentation as a solved preprocessing step. On the same 2mm × 2mm Xenium breast tissue, 31 method variants report anywhere from 11% to 36% of cells as luminal epithelial and differ five-fold in how often transcripts from one cell type bleed into neighboring cells, differences large enough to change biological conclusions. This benchmark tests all 31 methods against three independent reference standards (the platform's own segmentation, H&E tissue morphology, and matched single-cell RNA-seq) and finds that each standard rewards a substantially different set of methods.

**Question:** Do segmentation methods transfer well to Xenium spatial transcriptomics, does method choice meaningfully change downstream cell-type calls, and can we benchmark segmentation quality without relying on any single reference?

![Cell type annotation across segmentation methods](results/figures/celltype_spatial_by_method.png)
*Five representative methods over the same 2mm × 2mm ROI. Baysor without a prior (rightmost) suppresses luminal identity in stromal-adjacent zones and drops the luminal epithelial fraction from 36% to 11%, while Voronoi (M) reproduces 10x native composition within 2 percentage points.*

For complete analysis and extended results tables, see [FULL_PROJECT.md](FULL_PROJECT.md).

---

## Evaluation Framework

Methods are evaluated along two orthogonal axes. The first is a **factorial design** that decomposes segmentation into nuclear detection × expansion strategy, cleanly separating detection quality from expansion choice. Four nuclear detectors (CellPose, StarDist, Mesmer, 10x Ranger) cross against five expansion families (geometric 10/20µm, Voronoi, watershed, Baysor PSC sweep), plus whole-cell NN methods (Cellpose cyto3, Mesmer WC) that bypass the factorial structure entirely.

The second axis is a **three-anchor benchmark** that avoids privileging any single reference:

| Anchor | Information source | Strength | Blind spot |
| --- | --- | --- | --- |
| **B1: 10x native** | Proprietary DAPI-based algorithm | Practical standard; what most users see | Black-box expansion; biases invisible to B1 |
| **B2: H&E morphology** | DAPI + eosin whole-cell segmentation (Mesmer WC) | Real cytoplasm boundaries from tissue | Pre-IF registration artifacts; z-overlap |
| **B3: scRNA-seq reference** | Dissociated single-cell data, GSE243275 | True single-cell expression profiles | Dissociation bias; no spatial context |

When the three anchors agree, confidence is high. When they disagree, the disagreement pattern shows what each anchor is actually measuring. A method that scores well on B1 but poorly on B2 is reproducing the platform's DAPI-expansion logic, not tissue morphology.

---

## Dataset

**Xenium FFPE Human Breast (Custom Add-on Panel)**, Janesick et al. 2023 ([dataset page](https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-with-custom-add-on-panel-1-standard)). Invasive ductal carcinoma; 2mm × 2mm ROI (~23,600 cells, ~3.4M transcripts, 380-gene panel). Registered H&E image provides hematoxylin (DAPI surrogate, r = 0.896) and eosin (cytoplasm signal) channels via `skimage.color.rgb2hed()`. Matched scRNA-seq + Visium from the same tissue blocks: GEO [GSE243275](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243275).

---

## Methods Tested (31 total)

| Family | Variants |
| --- | --- |
| Nuclear-only | CellPose `nuclei`, StarDist `2D_versatile_fluo`, Mesmer nuclear, 10x Ranger |
| Voronoi | CellPose / StarDist / Mesmer / 10x Ranger seeds |
| Geometric 10µm / 20µm | `skimage.expand_labels`, all four detectors |
| Watershed | DAPI gradient + nuclear seeds; three detectors |
| Baysor PSC sweep | CP prior at PSC 0.0 / 0.2 / 0.5 / 0.8 / 1.0; all four detectors at PSC 1.0 |
| Whole-cell NN | Cellpose cyto3 (DAPI / DAPI+eosin / DAPI+density); Mesmer WC (DAPI+eosin / DAPI+density) |

Nuclear-only methods capture 35–52% of transcripts and are excluded from downstream figures past the recovery section.

---

## Results

### Detection and expansion are separable

Mesmer produces the best nuclear detections regardless of expansion strategy (Voronoi M: ARI 0.686 vs. 10x native; Baysor M prior: ARI 0.518). 10x Ranger (purpose-built for Xenium) matches CellPose and StarDist on nuclear quality alone; its 99% transcript capture in the 10x native output comes from its proprietary expansion, not from larger nuclei. For Baysor, PSC acts as a threshold rather than a gradient. Below PSC 0.2, cell counts, ARI, and violation rates are nearly identical to the no-prior baseline. At PSC 0.8 and above, cell counts jump to ~30,000, matched pairs nearly double, and Moran's I rises from 0.036 to 0.219, converting spatially diffuse disagreement into structured disagreement at tissue boundaries.

### Platform compatibility and boundary quality are opposed

Voronoi methods reproduce 10x native cell-type composition within 1–3 percentage points and reach ARI 0.58–0.69 against B1. Against the H&E anchor (B2), the ranking reverses: Cellpose cyto3 DAPI+density reaches ARI 0.807 and Mesmer WC density 0.776, while 10x native scores only 0.590, lower than 26 of 31 tested methods. Methods with a positive B2 vs. B1 delta (whole-cell NN, Baysor prior, StarDist-seeded expansion) track morphology; methods with a negative delta (Voronoi CP, Voronoi M, geometric with 10x Ranger) track the platform standard.

Spearman rank correlations across 28 non-anchor methods: B1 vs. B3 ρ = 0.832 (p < 0.0001), B1 vs. B2 ρ = 0.139 (p = 0.49), B2 vs. B3 ρ = 0.006 (p = 0.98). B1 and B3 are largely redundant; both reward high transcript capture. B2 is orthogonal to both. In the scRNA-seq reference space, nuclear-seeded expansion methods and 10x native cluster together (centroid distance 3.47–3.58). Whole-cell NN methods form an intermediate tier (3.68–4.30), and Baysor PSC ≥ 0.8 sits at 4.22–4.38 while Baysor PSC ≤ 0.5 lands at 4.61–4.65, a gap that holds regardless of detector.

### A reference-free quality axis

Eleven Tier 1 marker pairs (e.g., CD3E + GATA3, MS4A1 + KRT14) define biologically impossible co-expression events; a cell expressing both members of any pair almost certainly contains transcripts from two adjacent cells merged by the segmentation. Cellpose cyto3 DAPI achieves the lowest violation rate at 0.77% (0.14 per 1000 transcripts), three to eight times lower than any Voronoi or geometric method. Voronoi methods and 10x native cluster together at 4.49–6.45%, while Baysor PSC ≥ 0.8 falls at 2.17–2.34%. High B1 ARI is weakly negatively correlated with low violation rate: methods that best reproduce 10x native clustering tend to have higher cross-lineage contamination, because both are reproducing the same boundary placement errors.

![Negative marker analysis: biology-grounded segmentation quality](results/figures/negative_marker.png)
*Left: per-method violation rates across all 31 methods. Center: per-pair heatmap showing which marker pairs drive violations in which methods. Right: violation rate vs. median transcripts per cell; whole-cell NN methods achieve lower violations at comparable or higher transcript capture.*

### Cross-lineage bleed

The bleed analysis scores T cells by mean expression of CAF marker genes and maps which T cells sit near CAF-rich stroma. Under every centroid-based and gradient method (including 10x native), roughly 38–52% of T cells score above the high-bleed threshold, with median T-cell-to-CAF distances of 15–33µm. Mesmer WC density is qualitatively different: only 9.6% of its T cells are high-bleed, with a median T-cell-to-CAF distance of 131µm. High-bleed T cells under Mesmer WC are not adjacent to CAF boundaries; the violations that remain are not a proximity artifact. This four-to-five-fold reduction over every other method, including Cellpose cyto3, is the largest spatial signal in the benchmark. The cluster 3 contamination test supports this: methods with broader expansion (Voronoi CP: CAF-to-luminal marker ratio 3.69) pull proportionally more stromal transcripts into luminal cells than Baysor prior methods (M prior: 2.90).

![T cells expressing CAF markers: spatial distribution across methods](results/figures/cross_lineage_bleed.png)
*T cells (colored circles) scored by mean CAF marker expression, overlaid on CAF centroids (gray). Under centroid-based methods, high-bleed T cells saturate the stromal boundary across the full tissue. Under Mesmer WC (DAPI+density), 9.6% of T cells are high-bleed vs. 38–52% under all other methods, and the remaining violations are not spatially clustered at boundaries.*

---

## Cross-Benchmark Summary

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

---

## Repo Layout

```text
segmentation-benchmark/
├── environment.yml          # conda env (CellPose, Scanpy, Squidpy, SpatialData, ...)
├── data/
│   ├── raw/                 # downloaded Xenium bundle (gitignored)
│   └── processed/           # cropped ROI + derived files (gitignored)
├── src/segbench/
│   ├── constants.py         # method metadata, cell-type annotations, negative marker pairs
│   ├── io.py                # load Xenium bundle, ROI cropping
│   ├── segmentation/        # per-method wrappers (CellPose, StarDist, Mesmer, Baysor)
│   ├── quantify.py          # transcript aggregation -> per-cell AnnData
│   ├── compare.py           # cross-method comparison metrics
│   ├── spatial.py           # spatial structure of disagreement
│   └── style.py             # shared matplotlib theme
├── scripts/                 # CLI entry points
├── results/{figures,tables}/
└── tests/
```

## Environment Setup

The project uses three toolchains: a main conda env for CellPose + Scanpy/Squidpy/SpatialData, a separate env for StarDist (TensorFlow-based), and Julia for Baysor. Mesmer runs via Docker.

```bash
# Main env
conda env create -f environment.yml && conda activate segbench

# StarDist (separate env)
conda create -n stardist python=3.10
conda run -n stardist pip install stardist tensorflow-cpu

# Mesmer
docker pull vanvalenlab/deepcell-applications:latest

# Baysor (Julia 1.10)
juliaup add 1.10
julia +1.10 -e 'using Pkg; Pkg.add(PackageSpec(url="https://github.com/kharchenkolab/Baysor.git", rev="v0.7.1")); Pkg.build("Baysor")'
```

See [`scripts/run_mesmer.sh`](scripts/run_mesmer.sh) and [`scripts/run_baysor.sh`](scripts/run_baysor.sh) for Docker and Julia invocations.
