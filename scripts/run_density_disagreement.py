"""Mellon cell-state density vs. segmentation-method disagreement.

For each 10x-native-anchored pairwise comparison, tests whether cells where the
two methods' cell-type calls disagree sit in lower-density regions of 10x
native's phenotypic (PCA) space than cells where they agree -- i.e. whether
segmentation disagreement concentrates on phenotypically ambiguous/transitional
cells (Mellon, Otto et al. 2024, Nature Methods).

Reads ``data/processed/roi/adata_10x.h5ad`` and the
``disagreement_table_10x_*.csv`` files produced by ``run_comparison.py``, and
writes ``results/tables/10x_log_density.csv`` and
``results/tables/density_disagreement_summary.csv``.

Usage::

    conda run -n segan python scripts/run_density_disagreement.py
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import mellon
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu
from segbench.segan.constants import COMPARISON_ORDER, METHOD_LABELS
from segbench.segan.load import load_method

TABLES_DIR = Path("results/tables")

# Nuclear detectors (CellPose/StarDist/Mesmer only — no 10x Ranger), the
# Voronoi/Baysor comparisons excluding the 10x-Ranger-seeded variants, and
# the three methods promoted after triage (see FULL_PROJECT.md "Promoted
# methods").
_METHODS = (
    ["cellpose", "stardist", "mesmer"]
    + [k for k, _ in COMPARISON_ORDER if "10x_ranger" not in k]
    + ["watershed_10x", "cellpose_cyto3_density", "mesmer_wholecell_density"]
)
COMPARISONS = {
    f"10x native vs. {METHOD_LABELS[k]}": f"disagreement_table_10x_{k}.csv"
    for k in _METHODS
}


def compute_log_density(adata: ad.AnnData, seed: int = 0) -> pd.Series:
    a = adata.copy()
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.pca(a, n_comps=30, random_state=seed)
    est = mellon.DensityEstimator(random_state=seed)
    log_density = est.fit_predict(a.obsm["X_pca"])
    return pd.Series(log_density, index=a.obs_names, name="log_density")


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    adata_10x = load_method("10x_native")
    print(f"Estimating 10x native cell-state density with Mellon ({adata_10x.n_obs} cells)...")
    log_density = compute_log_density(adata_10x)
    log_density.to_csv(TABLES_DIR / "10x_log_density.csv")

    _MATCHER_SUFFIXES = {"hungarian": "", "argmax": "_argmax"}
    for matcher_name, suffix in _MATCHER_SUFFIXES.items():
        print(f"\n{'='*60}\nCluster alignment: {matcher_name}\n{'='*60}")
        rows = []
        for label, fname_base in COMPARISONS.items():
            fname = fname_base.replace(".csv", f"{suffix}.csv")
            if not (TABLES_DIR / fname).exists():
                print(f"\n=== {label}: skipped (file not found) ===")
                continue
            disagreement = pd.read_csv(TABLES_DIR / fname)
            disagreement["log_density"] = disagreement["id_a"].map(log_density)

            agree = disagreement.loc[disagreement["disagree"] == 0.0, "log_density"].dropna()
            disagree = disagreement.loc[disagreement["disagree"] == 1.0, "log_density"].dropna()

            stat, p = mannwhitneyu(disagree, agree, alternative="two-sided")
            row = {
                "comparison": label,
                "n_agree": len(agree),
                "n_disagree": len(disagree),
                "median_log_density_agree": agree.median(),
                "median_log_density_disagree": disagree.median(),
                "mannwhitney_u": stat,
                "p_value": p,
            }
            rows.append(row)
            print(f"\n=== {label} ({matcher_name}): density vs. disagreement ===")
            print(row)

        summary = pd.DataFrame(rows)
        summary.to_csv(TABLES_DIR / f"density_disagreement_summary{suffix}.csv", index=False)


if __name__ == "__main__":
    main()
