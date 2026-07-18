# Segmentation Benchmarking on Xenium Spatial Transcriptomics

**TL;DR:** On the same tissue, 33 cell-segmentation method variants disagree wildly — 11–40% of cells called "luminal epithelial" depending on method, and a 5x range in how often transcripts leak between neighboring cells. This repo benchmarks all 33 against three independent references (the platform's own segmentation, real H&E morphology, and matched scRNA-seq) and shows that **each reference rewards a different, mostly non-overlapping set of methods** — so "best segmentation method" is not a well-posed question without saying which reference you mean.

![Cell type annotation across segmentation methods](results/figures/celltype_spatial_by_method.png)
*Luminal epithelial cells (pink), three methods, same tissue. The ductal structure visible on the left dissolves under Baysor without a nuclear prior (right).*

**Full write-up with every table and figure: [FULL_PROJECT.md](FULL_PROJECT.md)**

---

## The question

Do segmentation methods transfer well to Xenium spatial transcriptomics? Does method choice meaningfully change downstream cell-type calls? Can segmentation quality be benchmarked without leaning on any single reference as ground truth?

## How it's set up

- **Factorial design:** 4 nuclear detectors (CellPose, StarDist, Mesmer, 10x Ranger) × ~6 expansion strategies (Voronoi, geometric 10/20µm, watershed, Baysor PSC sweep) + 5 whole-cell neural-net methods run directly = **33 method variants**, one 2mm×2mm Xenium breast tumor ROI.
- **Three anchors, no single ground truth:**

  | Anchor | What it measures against | Blind spot |
  | --- | --- | --- |
  | 10x native | The platform's own DAPI-based segmentation | Black-box expansion, not "true" |
  | H&E morphology | Real cytoplasm boundaries (registered eosin channel) | Pre-IF registration artifacts |
  | scRNA-seq reference | True single-cell expression profiles (GSE243275) | Dissociation bias, no spatial context |

- **One reference-free check:** biologically impossible marker co-expression (e.g., a cell strongly positive for both a T-cell and an epithelial marker) as a segmentation-error signal that doesn't depend on any anchor at all.

## Headline results

| Finding | Detail |
| --- | --- |
| Detection and expansion are separable | Mesmer gives the best nuclei under *any* expansion strategy; 10x Ranger's 99% transcript capture comes entirely from its proprietary expansion, not better nuclei. |
| Platform-agreement ≠ morphology-agreement | Methods that best match 10x native (Voronoi, ARI 0.58–0.69) are *not* the methods that best match H&E cytoplasm (whole-cell NN, ARI up to 0.807). 10x native itself scores only 0.590 against H&E — worse than 26 of 33 methods. |
| The anchors mostly don't agree | Spearman ρ(B1,B3) = 0.83, but ρ(B1,B2) = 0.14 and ρ(B2,B3) = 0.006. Platform-agreement and single-cell-fidelity move together; morphology is orthogonal to both. |
| Boundary contamination varies 8x | Cellpose cyto3 (DAPI-only) has the lowest cross-lineage marker-bleed rate (0.77%); Voronoi/10x-native-like methods cluster at 4.5–6.5%. |
| One method looks different everywhere | Mesmer whole-cell (DAPI+density) has by far the lowest T-cell/CAF marker bleed (9.6% of T cells vs. 38–52% for every other method), and its high-bleed cells aren't even near CAF boundaries — i.e., the residual error isn't a proximity artifact. |

See [FULL_PROJECT.md](FULL_PROJECT.md) for the full 33-method tables, every figure, and the per-benchmark writeups.

## Dataset

Xenium FFPE Human Breast, custom add-on panel (Janesick et al. 2023, *Nat Commun*) — [dataset page](https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-with-custom-add-on-panel-1-standard). 2mm×2mm ROI, ~23,600 cells, ~3.4M transcripts, 380-gene panel. Matched scRNA-seq/Visium from the same blocks: [GSE243275](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243275). Details, ROI-selection method, and file-format gotchas: [docs/dataset.md](docs/dataset.md).

## Repo layout

One Python package (`segbench`), one `Snakefile`, three pipeline stages — each in its own conda env so the heavy image-processing toolchain never has to coexist with the lightweight analysis env:

```text
segbench/segimg/   raw Xenium bundle + H&E  -> per-method label masks   (PyTorch, Docker, Julia)
segbench/segcore/  masks + transcripts      -> SpatialData .zarr        (light, no PyTorch/TF)
segbench/segan/    SpatialData              -> comparison tables/figures (scanpy/squidpy, no image libs)
```

Full layout, environment setup, and run commands: [docs/dataset.md](docs/dataset.md) · [TEST.md](TEST.md) for testing conventions.

## Quickstart

```bash
conda env create -f environment.yml && conda activate segan   # analysis env
snakemake -n                                                   # dry run, see the DAG
snakemake --cores 4                                             # full pipeline (needs segimg/segcore envs too)
```

See [FULL_PROJECT.md#environment-setup](FULL_PROJECT.md#environment-setup) for the segimg/segcore envs (CellPose, StarDist, Mesmer, Baysor) needed to regenerate masks from scratch.
