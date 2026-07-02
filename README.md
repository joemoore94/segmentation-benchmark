# Segmentation Benchmarking on Xenium Spatial Transcriptomics

**Question:** Do segmentation methods transfer well to Xenium spatial transcriptomics, does method choice meaningfully change downstream cell-type calls, and can we benchmark segmentation quality without relying on any single reference?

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

When the three anchors agree, confidence is high. When they disagree, the pattern of disagreement reveals what each anchor is actually measuring. A method that scores well on B1 but poorly on B2 is reproducing the platform's DAPI-expansion logic, not tissue morphology.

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

## Key Findings

### The factorial design cleanly separates detection from expansion

Mesmer produces the best nuclear detections regardless of which expansion follows (Voronoi M: ARI 0.686 vs. 10x native; Baysor M prior: ARI 0.518). 10x Ranger — purpose-built for Xenium — is comparable to CellPose and StarDist on nuclear detection quality alone; its 99% transcript capture in the 10x native output comes entirely from its proprietary expansion, not from larger nuclei.

### Voronoi outperforms Baysor on platform compatibility, but not on boundary quality

Voronoi methods reproduce 10x native cell-type composition within 1–3 percentage points and achieve ARI 0.58–0.69 (vs. Baysor PSC=1.0 at 0.50–0.53). Baysor without a prior fundamentally reshapes apparent tissue composition: luminal epithelial drops from 36.5% to 10.7% while CAFs rise to 37.2%, because the density model's smaller cells accumulate too few luminal markers in stromal-adjacent regions.

### The H&E anchor reveals a ranking invisible to Benchmark 1

Whole-cell NN methods, which score only modestly against 10x native (ARI 0.54–0.62), top the H&E ranking: Cellpose cyto3 DAPI+density reaches ARI 0.807, Mesmer WC density 0.776. More strikingly, 10x native itself scores only 0.590 against the H&E anchor — lower than 26 of 31 tested methods. Methods that score high on B1 are reproducing the platform's DAPI-expansion logic, not real cytoplasm boundaries. The B2 − B1 delta cleanly divides the method space: methods with positive deltas (whole-cell NN, Baysor prior, StarDist-seeded expansion) follow morphology; methods with negative deltas (Voronoi CP, Voronoi M, geometric with 10x Ranger) follow the platform standard.

### The scRNA-seq anchor resolves three tiers, not a continuous ranking

In the shared 30-PC reference space fit on scRNA-seq data (62% variance explained), all nuclear-seeded expansion methods — Voronoi (3.48–3.54), geometric (3.47–3.56), watershed (3.47–3.58) — land in the same band as 10x native (3.50). The expansion algorithm does not matter once transcripts are fully captured; what matters is whether cytoplasm signal is present. Whole-cell NN methods form an intermediate tier (3.68–4.30). Baysor PSC ≥ 0.8 sits at 4.22–4.38 and Baysor PSC ≤ 0.5 at 4.61–4.65 — a gap of ~0.8 units that persists regardless of which detector provides the prior.

### The negative marker analysis reveals a fourth, reference-free axis

Eleven Tier 1 marker pairs (e.g., CD3E + GATA3, MS4A1 + KRT14) define biologically impossible co-expression events. A cell expressing both members of any pair almost certainly contains transcripts from two adjacent cells merged by the algorithm. Whole-cell NN methods have by far the lowest violation rates: Cellpose cyto3 DAPI achieves 0.77% (0.14 per 1000 tx) — three to eight times lower than any Voronoi or geometric method. Voronoi methods and 10x native cluster together at 4.49–6.45%, while Baysor PSC ≥ 0.8 falls at 2.17–2.34%. High B1 ARI is weakly negatively correlated with low violation rate: methods that best reproduce 10x native clustering tend to have higher cross-lineage boundary contamination because both are reproducing the same boundary placement errors.

### Cross-lineage bleed exposes a qualitative step-change for Mesmer WC

The bleed analysis scores T cells by mean expression of CAF marker genes and maps which T cells sit near CAF-rich stroma. Under every centroid-based and gradient method — including 10x native — roughly 38–52% of T cells score above the high-bleed threshold, with median T-cell-to-CAF distances of 15–33µm. Mesmer WC density is qualitatively different: only 9.6% of its T cells are high-bleed, with a median T-cell-to-CAF distance of 131µm. High-bleed T cells under Mesmer WC are not adjacent to CAF boundaries at all; the violations that do occur are not a proximity artifact. This four-to-five-fold reduction over every other method — including Cellpose cyto3, its closest whole-cell NN peer — is the largest spatial signal in the benchmark.

### Baysor's PSC parameter exhibits a sharp threshold, not a gradient

At PSC ≤ 0.2, the prior barely constrains the density model: cell counts, ARI, and violation rates are nearly identical to the no-prior baseline. Between PSC 0.2 and 0.5, violation rates begin dropping (4.71% → 3.28%) even though ARI and matched-pair counts remain near baseline. At PSC ≥ 0.8, nuclear transcripts are locked tightly enough to prevent merging: cell counts jump to ~30,000, matched pairs nearly double, ARI increases from 0.32 to 0.49, and violations fall to 2.17–2.23%. Moran's I jumps from 0.036 to 0.219 at PSC = 0.8, indicating that the prior converts Baysor's diffuse, spatially random disagreement into structured disagreement concentrated at tissue boundaries.

### Cluster 3 contamination test confirms boundary artifacts in luminal subtypes

Among the four luminal epithelial subclusters, cluster 3 (NNMT/LUM/POSTN) expresses canonical CAF markers and appears late in the Leiden resolution sweep (not emerging until resolution 0.9). A cross-method stromal-to-luminal marker ratio test confirms this signal is at least partly a boundary artifact: methods with broader expansion (Voronoi CP: ratio 3.69, Voronoi M: 3.47) pull proportionally more CAF transcripts into these cells than Baysor prior methods (M prior: 2.90, CP prior: 3.13).

### The three anchors are near-orthogonal

Spearman rank correlations across 28 non-anchor methods: B1 vs. B3 ρ = 0.832 (p < 0.0001), B1 vs. B2 ρ = 0.139 (p = 0.49), B2 vs. B3 ρ = 0.006 (p = 0.98). B1 and B3 are largely redundant — both reward high transcript capture and accurate boundary placement. B2 is orthogonal to both: morphological agreement is independent of scRNA-seq agreement and platform compatibility. Only one method appears in the top-10 on all three anchors: Watershed (10x) (B1 = 0.664, B2 = 0.711, B3 = 3.51) — a generalist that avoids each anchor's specific failure mode without leading on any.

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
