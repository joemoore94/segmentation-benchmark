"""Negative marker analysis: biology-grounded segmentation quality metric.

For each segmentation method, scores cells by the rate of biologically
impossible co-expression patterns. A cell co-expressing CD3E (T cell) and
GATA3 (luminal epithelial) is almost certainly a segmentation artifact where
two adjacent cells' transcripts were merged into one.

Unlike ARI-based metrics, this requires no single method as ground truth -
the biological exclusivity of lineage markers is the reference.

Reads:  data/processed/roi/adata_*.h5ad
Writes: results/tables/negative_marker_violations.csv
        results/tables/negative_marker_summary.csv
        results/tables/negative_marker_calibrated_thresholds.csv
        results/figures/negative_marker.png
        results/figures/negative_marker_pairs.png
        results/figures/negative_marker_calibrated.png

Usage::

    conda run -n segan python scripts/run_negative_marker.py
"""

from __future__ import annotations

from pathlib import Path
from typing import cast

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
import seaborn as sns

from segbench.segan.compare import score_and_assign
from segbench.segan.constants import (
    CELLTYPE_COLORS,
    METHOD_COLORS,
    METHOD_LABELS,
    NEGATIVE_PAIRS_TIER1,
    NEGATIVE_PAIRS_TIER2,
    NUCLEAR_ONLY,
)
from segbench.segan.load import load_method, method_exists
from segbench.segan.style import apply_style, spread_labels
TABLES = Path("results/tables")
FIGURES = Path("results/figures")

MIN_COUNTS = 2

# Percentile of a gene's background (non-expected-cell-type) count
# distribution used as its calibrated violation threshold -- see
# calibrate_thresholds(). The flat MIN_COUNTS=2 cutoff below is unaffected
# and remains the headline metric; the calibrated version is an additional,
# side-by-side robustness check (see run_negative_marker docstring).
BACKGROUND_PCT = 99

# NEGATIVE_PAIRS_TIER1/TIER2 use singular cell-type labels ("T cell") while
# score_and_assign (via CANONICAL_MARKERS) returns plural ones ("T cells");
# only the entries that actually differ need an alias.
_TYPE_ALIASES = {
    "T cell": "T cells",
    "B cell": "B cells",
    "Macrophage": "Macrophages",
    "Adipocyte": "Adipocytes",
    "Plasma cell": "Plasma cells",
    "CAF": "CAFs",
}

_ALL_METHODS = [
    # Reference
    ("10x_native",                   "adata_10x.h5ad"),
    # Nuclear-only detectors
    ("cellpose",                     "adata_cellpose.h5ad"),
    ("stardist",                     "adata_stardist.h5ad"),
    ("mesmer",                       "adata_mesmer.h5ad"),
    ("10x_ranger",                   "adata_10x_ranger.h5ad"),
    # Voronoi expansion
    ("voronoi",                      "adata_voronoi.h5ad"),
    ("voronoi_stardist",             "adata_voronoi_stardist.h5ad"),
    ("voronoi_mesmer",               "adata_voronoi_mesmer.h5ad"),
    ("voronoi_10x_ranger",           "adata_voronoi_10x_ranger.h5ad"),
    # Geometric expansion 10µm
    ("cellpose_exp10um",             "adata_cellpose_exp10um.h5ad"),
    ("stardist_exp10um",             "adata_stardist_exp10um.h5ad"),
    ("mesmer_exp10um",               "adata_mesmer_exp10um.h5ad"),
    ("10x_ranger_exp10um",           "adata_10x_ranger_exp10um.h5ad"),
    # Geometric expansion 20µm
    ("cellpose_exp20um",             "adata_cellpose_exp20um.h5ad"),
    ("stardist_exp20um",             "adata_stardist_exp20um.h5ad"),
    ("mesmer_exp20um",               "adata_mesmer_exp20um.h5ad"),
    ("10x_ranger_exp20um",           "adata_10x_ranger_exp20um.h5ad"),
    # Watershed expansion
    ("watershed_10x",                "adata_watershed_10x.h5ad"),
    ("watershed_stardist",           "adata_watershed_stardist.h5ad"),
    ("watershed_mesmer",             "adata_watershed_mesmer.h5ad"),
    # Baysor PSC sweep (CellPose prior)
    ("baysor",                       "adata_baysor.h5ad"),
    ("baysor_prior",                 "adata_baysor_prior.h5ad"),
    ("baysor_prior_c05",             "adata_baysor_prior_c05.h5ad"),
    ("baysor_prior_c08",             "adata_baysor_prior_c08.h5ad"),
    ("baysor_prior_c10",             "adata_baysor_prior_c10.h5ad"),
    # Baysor other detectors at PSC=1.0
    ("baysor_stardist_prior_c10",    "adata_baysor_stardist_prior_c10.h5ad"),
    ("baysor_mesmer_prior_c10",      "adata_baysor_mesmer_prior_c10.h5ad"),
    ("baysor_10x_ranger_prior_c10",  "adata_baysor_10x_ranger_prior_c10.h5ad"),
    # Whole-cell NN
    ("cellpose_cyto3",               "adata_cellpose_cyto3.h5ad"),
    ("cellpose_cyto3_eosin",         "adata_cellpose_cyto3_eosin.h5ad"),
    ("cellpose_cyto3_density",       "adata_cellpose_cyto3_density.h5ad"),
    ("mesmer_wholecell_eosin",       "adata_mesmer_wholecell_eosin.h5ad"),
    ("mesmer_wholecell_density",     "adata_mesmer_wholecell_density.h5ad"),
]


def _get_counts(adata: ad.AnnData, gene: str) -> np.ndarray:
    if gene not in adata.var_names:
        return np.zeros(adata.n_obs)
    idx = list(adata.var_names).index(gene)
    col = adata.X[:, idx]
    if sp.issparse(col):
        return np.asarray(col.todense()).ravel()
    return np.asarray(col).ravel()


def score_method(
    adata: ad.AnnData,
    pairs: list[tuple[str, str, str, str]],
    min_counts: int = MIN_COUNTS,
) -> pd.DataFrame:
    rows = []
    for gene_a, gene_b, type_a, type_b in pairs:
        counts_a = _get_counts(adata, gene_a)
        counts_b = _get_counts(adata, gene_b)
        violations = (counts_a >= min_counts) & (counts_b >= min_counts)
        rows.append({
            "gene_a": gene_a,
            "gene_b": gene_b,
            "type_a": type_a,
            "type_b": type_b,
            "pair": f"{gene_a}+{gene_b}",
            "n_violations": int(violations.sum()),
            "violation_rate": violations.mean(),
        })
    return pd.DataFrame(rows)


def contamination_score(
    adata: ad.AnnData,
    pairs: list[tuple[str, str, str, str]],
) -> np.ndarray:
    total = np.asarray(adata.X.sum(axis=1)).ravel().astype(float)
    total = np.maximum(total, 1.0)
    score = np.zeros(adata.n_obs)
    for gene_a, gene_b, _, _ in pairs:
        ca = _get_counts(adata, gene_a)
        cb = _get_counts(adata, gene_b)
        score += np.minimum(ca, cb)
    return cast(np.ndarray, score / total)


def _gene_expected_types(pairs: list[tuple[str, str, str, str]]) -> dict[str, str]:
    """Map each gene to the single cell type it's expected to mark.

    Every gene in NEGATIVE_PAIRS_TIER1/TIER2 names the same expected cell
    type across all of its pair occurrences, so this is safe to build as a
    flat dict (the assertion catches it if that ever stops being true).
    """
    expected: dict[str, str] = {}
    for gene_a, gene_b, type_a, type_b in pairs:
        for gene, ct in ((gene_a, type_a), (gene_b, type_b)):
            ct = _TYPE_ALIASES.get(ct, ct)
            assert expected.setdefault(gene, ct) == ct, (
                f"{gene}: expected cell type {expected[gene]!r} vs {ct!r}"
            )
    return expected


def calibrate_thresholds(
    pairs: list[tuple[str, str, str, str]],
    pct: float = BACKGROUND_PCT,
    floor: int = MIN_COUNTS,
) -> pd.DataFrame:
    """Per-gene violation threshold, calibrated to each gene's own background.

    The flat MIN_COUNTS cutoff flags a violation whenever both genes in a
    pair hit >=2 raw counts, regardless of how often a gene crosses that bar
    in cells that legitimately don't express it -- a highly-expressed gene
    (GATA3, LUM) crosses "2" far more often by chance than a lowly-expressed
    one (CD3E), so a flat cutoff over- and under-flags depending on each
    gene's own baseline.

    "Background" cells for a gene are cells 10x native's score_and_assign
    does NOT call that gene's expected cell type -- computed once from 10x
    native only and reused for every method, so a method's own boundary
    contamination can't inflate its own threshold. score_and_assign (marker-
    score based) rather than a Leiden-cluster-ID lookup, because Leiden
    cluster numbering is not stable across scanpy/igraph/leidenalg versions
    even at a fixed seed (see TEST.md#known-limitations) -- confirmed
    directly while building this: looking up a specific historical cluster
    ID resolves to a different cell type in this environment.
    """
    ref = load_method("10x_native")
    cell_type = score_and_assign(ref, set(ref.var_names))

    rows = []
    for gene, expected_ct in _gene_expected_types(pairs).items():
        counts = _get_counts(ref, gene)
        background = counts[(cell_type != expected_ct).to_numpy()]
        bg_pct = float(np.percentile(background, pct)) if len(background) else 0.0
        threshold = max(floor, int(np.ceil(bg_pct)))
        rows.append({
            "gene": gene,
            "expected_cell_type": expected_ct,
            "n_background_cells": int(len(background)),
            f"background_p{pct:g}": bg_pct,
            "threshold": threshold,
        })
    return pd.DataFrame(rows)


def score_method_calibrated(
    adata: ad.AnnData,
    pairs: list[tuple[str, str, str, str]],
    thresholds: dict[str, int],
) -> pd.DataFrame:
    rows = []
    for gene_a, gene_b, _, _ in pairs:
        counts_a = _get_counts(adata, gene_a)
        counts_b = _get_counts(adata, gene_b)
        threshold_a = thresholds[gene_a]
        threshold_b = thresholds[gene_b]
        violations = (counts_a >= threshold_a) & (counts_b >= threshold_b)
        rows.append({
            "pair": f"{gene_a}+{gene_b}",
            "threshold_a": threshold_a,
            "threshold_b": threshold_b,
            "n_violations_calibrated": int(violations.sum()),
            "violation_rate_calibrated": violations.mean(),
        })
    return pd.DataFrame(rows)


def filter_nuclear_only(
    summary_df: pd.DataFrame, detail_df: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Drop nuclear-only methods, excluded from this analysis throughout."""
    plot_summary = summary_df[~summary_df["method_key"].isin(NUCLEAR_ONLY)].copy()
    nuclear_labels = {METHOD_LABELS[k] for k in NUCLEAR_ONLY}
    plot_detail = detail_df[~detail_df["method"].isin(nuclear_labels)].copy()
    return plot_summary, plot_detail


def make_figure(plot_summary: pd.DataFrame, plot_detail: pd.DataFrame) -> None:
    """Build both negative-marker figures from the (already
    nuclear-only-filtered) summary/detail tables -- see filter_nuclear_only().

    Separated from main() so the figures can be rebuilt from the
    already-saved CSVs (results/tables/negative_marker_{summary,violations}.csv)
    without re-running the full 29-method scoring pass -- see TEST.md's
    "expensive analysis scripts" pattern and "use a fast isolated repro"
    lesson.
    """
    _fig_rate_and_scatter(plot_summary)
    _fig_per_pair(plot_summary, plot_detail)


def _fig_rate_and_scatter(plot_summary: pd.DataFrame) -> None:
    """Bar chart + scatter -> negative_marker.png.

    Both panels put their dense, 29-method axis on Y (vertical, unbounded --
    a README reader scrolls) rather than X (bounded to whatever width the
    image renders at) so per-method labels stay legible regardless of embed
    width. See TEST.md's "resize to the real embed width" lesson: this was
    verified by resizing the saved PNG down to 900px and reading *that*, not
    by eyeballing the native ~6000px file, which stays crisp at any zoom
    level no matter how illegible the same pixels are once shrunk to a
    typical rendered-README column width.
    """
    apply_style()
    n_methods = len(plot_summary)
    fig, (ax_a, ax_c) = plt.subplots(
        1, 2, figsize=(24, 0.55 * n_methods + 6),
        gridspec_kw={"width_ratios": [0.8, 1.5], "wspace": 0.4},
    )

    order = plot_summary.sort_values("tier1_violation_rate", ascending=True)

    colors = [METHOD_COLORS.get(k, "#999999") for k in order["method_key"]]
    ax_a.barh(range(len(order)), order["tier1_violation_rate"] * 100, color=colors)
    ax_a.set_yticks(range(len(order)))
    ax_a.set_yticklabels(order["method"], fontsize=19)
    ax_a.set_ylim(-0.7, len(order) - 0.3)
    ax_a.set_xlabel("Cells with Tier 1\nviolation (%)", fontsize=19)
    ax_a.tick_params(axis="x", labelsize=15)
    ax_a.set_title("Violation rate", fontweight="bold", fontsize=22)

    for _, row in plot_summary.iterrows():
        ax_c.scatter(
            row["median_tx_per_cell"], row["tier1_violation_rate"] * 100,
            color=METHOD_COLORS.get(row["method_key"], "#999999"),
            s=220, zorder=5, edgecolors="white", linewidth=1.2,
        )
    # Label only the extremes on each axis plus the reference -- with ~25
    # points, labeling all of them produced overlapping/illegible text at any
    # size that fits a README. adjust_text's force-directed solver was tried
    # here too (as for the rank-bump chart) and kept resolving one collision
    # (label on top of a neighboring point) by creating another (label on top
    # of a neighboring label) -- see TEST.md. Placing every callout in a
    # single right-margin column via spread_labels(), like the rank-bump
    # chart's side columns, is collision-free by construction regardless of
    # how tightly the underlying points cluster.
    n_callouts = 6
    callout_keys = list(set(
        plot_summary.nlargest(n_callouts, "tier1_violation_rate")["method_key"]
    ) | set(
        plot_summary.nsmallest(n_callouts, "tier1_violation_rate")["method_key"]
    ) | {"10x_native"})
    callout_df = plot_summary[plot_summary["method_key"].isin(callout_keys)]

    y_of = {
        cast(str, row["method_key"]): cast(float, row["tier1_violation_rate"]) * 100
        for _, row in callout_df.iterrows()
    }
    min_gap = 0.45
    label_y = spread_labels(callout_keys, y_of, min_gap)

    for _, row in callout_df.iterrows():
        key = cast(str, row["method_key"])
        color = METHOD_COLORS.get(key, "#999999")
        ax_c.annotate(
            row["method"],
            xy=(row["median_tx_per_cell"], row["tier1_violation_rate"] * 100),
            xycoords="data",
            xytext=(1.04, label_y[key]), textcoords=("axes fraction", "data"),
            ha="left", va="center", fontsize=16, fontweight="bold", color=color,
            annotation_clip=False,
            arrowprops=dict(arrowstyle="-", color="gray", lw=0.6, shrinkB=5),
        )

    y_data_max = float((plot_summary["tier1_violation_rate"] * 100).max())
    yhi = max(y_data_max, max(label_y.values())) * 1.08
    ax_c.set_ylim(0, yhi)
    ax_c.set_xlabel("Median transcripts per cell", fontsize=19)
    ax_c.set_ylabel("Cells with Tier 1 violation (%)", fontsize=19)
    ax_c.tick_params(axis="both", labelsize=15)
    ax_c.set_title("Violation vs. transcript capture\n(6 highest, 6 lowest, and 10x native labeled)",
                   fontweight="bold", fontsize=22)

    fig.suptitle("Negative marker violation rate by method", fontweight="bold", fontsize=26)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIGURES / "negative_marker.png", dpi=200, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def _fig_per_pair(plot_summary: pd.DataFrame, plot_detail: pd.DataFrame) -> None:
    """Per-pair violation-rate heatmap -> negative_marker_pairs.png.

    Methods on Y (29 rows), pairs on X (11 short column labels) -- the
    opposite of what an earlier version of this figure did (pairs-as-rows,
    methods-as-columns), which put the 29-category axis on X and needed
    tiny rotated text to fit at any width a README actually renders an
    image at (see TEST.md's "resize to the real embed width" lesson). A
    29-row axis has no such ceiling: the image just gets taller, which
    costs a reader a scroll, not legibility. Same top-to-bottom
    violation-rate ordering as negative_marker.png's bar chart so the two
    images read as one view despite being separate files.
    """
    apply_style()
    order = plot_summary.sort_values("tier1_violation_rate", ascending=True)
    method_order = list(order["method"])
    tier1_pairs = [f"{a}+{b}" for a, b, _, _ in NEGATIVE_PAIRS_TIER1]
    n_methods = len(order)

    fig, ax = plt.subplots(figsize=(15, 0.52 * n_methods + 4))
    heatmap_data = plot_detail[plot_detail["pair"].isin(tier1_pairs)].pivot_table(
        index="method", columns="pair", values="violation_rate", fill_value=0
    )
    heatmap_data = heatmap_data.reindex(index=method_order, columns=tier1_pairs)
    sns.heatmap(
        heatmap_data * 100, annot=False, cmap="YlOrRd",
        ax=ax, cbar_kws={"label": "Violation rate (%)"},
        linewidths=0.5, linecolor="white",
    )
    ax.set_title("Per-pair violation rate (%)\n(same top-to-bottom order as negative_marker.png's bar chart)",
                 fontweight="bold", fontsize=20)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=17)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=15)
    cbar = ax.collections[0].colorbar
    assert cbar is not None  # sns.heatmap always adds one unless cbar=False
    cbar.ax.tick_params(labelsize=14)
    cbar.set_label("Violation rate (%)", fontsize=16)

    fig.tight_layout()
    fig.savefig(FIGURES / "negative_marker_pairs.png", dpi=200, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    all_pairs = NEGATIVE_PAIRS_TIER1 + NEGATIVE_PAIRS_TIER2

    print("Calibrating per-gene thresholds from 10x native background expression...")
    thresholds_df = calibrate_thresholds(all_pairs)
    thresholds_df.to_csv(TABLES / "negative_marker_calibrated_thresholds.csv", index=False)
    thresholds = dict(zip(thresholds_df["gene"], thresholds_df["threshold"]))
    print(thresholds_df.to_string(index=False))

    summary_rows = []
    detail_rows = []

    for key, _fname in _ALL_METHODS:
        if not method_exists(key):
            print(f"  {METHOD_LABELS[key]}: skipped (not found)")
            continue

        label = METHOD_LABELS[key]
        adata = load_method(key)
        print(f"\n=== {label} ({adata.n_obs} cells) ===")

        pair_df = score_method(adata, all_pairs)
        pair_df = pair_df.merge(
            score_method_calibrated(adata, all_pairs, thresholds), on="pair",
        )
        pair_df["method"] = label
        detail_rows.append(pair_df)

        total_tx = float(np.asarray(adata.X.sum(axis=1)).ravel().sum())
        median_tx = float(np.median(np.asarray(adata.X.sum(axis=1)).ravel()))

        tier1_df = score_method(adata, NEGATIVE_PAIRS_TIER1)
        counts_a_all = np.zeros(adata.n_obs, dtype=bool)
        counts_a_all_calibrated = np.zeros(adata.n_obs, dtype=bool)
        for gene_a, gene_b, _, _ in NEGATIVE_PAIRS_TIER1:
            ca = _get_counts(adata, gene_a)
            cb = _get_counts(adata, gene_b)
            counts_a_all |= (ca >= MIN_COUNTS) & (cb >= MIN_COUNTS)
            counts_a_all_calibrated |= (
                (ca >= thresholds[gene_a]) & (cb >= thresholds[gene_b])
            )
        tier1_violation_rate = counts_a_all.mean()
        tier1_violation_rate_calibrated = counts_a_all_calibrated.mean()

        cont = contamination_score(adata, all_pairs)

        summary_rows.append({
            "method": label,
            "method_key": key,
            "n_cells": adata.n_obs,
            "median_tx_per_cell": median_tx,
            "tier1_violation_rate": tier1_violation_rate,
            "tier1_violations": int(counts_a_all.sum()),
            "mean_contamination_score": cont.mean(),
            "median_contamination_score": float(np.median(cont)),
            "violations_per_1000tx": tier1_violation_rate * 1000 / max(median_tx, 1),
            "tier1_violation_rate_calibrated": tier1_violation_rate_calibrated,
            "tier1_violations_calibrated": int(counts_a_all_calibrated.sum()),
            "violations_per_1000tx_calibrated": (
                tier1_violation_rate_calibrated * 1000 / max(median_tx, 1)
            ),
        })
        print(f"  Tier 1 violation rate: {tier1_violation_rate:.4f} "
              f"({counts_a_all.sum()} / {adata.n_obs} cells)")
        print(f"  Tier 1 violation rate (calibrated): {tier1_violation_rate_calibrated:.4f} "
              f"({counts_a_all_calibrated.sum()} / {adata.n_obs} cells)")
        print(f"  Median tx/cell: {median_tx:.0f}")
        print(f"  Violations per 1000 tx: {summary_rows[-1]['violations_per_1000tx']:.2f}")

        for _, row in tier1_df.iterrows():
            if row["n_violations"] > 0:
                print(f"    {row['pair']}: {row['n_violations']} violations "
                      f"({row['violation_rate']:.4f})")

    summary_df = pd.DataFrame(summary_rows)
    summary_out = summary_df[[
        "method",
        "n_cells",
        "median_tx_per_cell",
        "tier1_violation_rate",
        "tier1_violations",
        "violations_per_1000tx",
        "tier1_violation_rate_calibrated",
        "tier1_violations_calibrated",
        "violations_per_1000tx_calibrated",
    ]]
    summary_out.to_csv(TABLES / "negative_marker_summary.csv", index=False)

    detail_df = pd.concat(detail_rows, ignore_index=True)
    detail_df.to_csv(TABLES / "negative_marker_violations.csv", index=False)

    print("\n=== Summary ===")
    print(summary_out.to_string(index=False))

    # ---------------------------------------------------------------- figure
    plot_summary, plot_detail = filter_nuclear_only(summary_df, detail_df)
    make_figure(plot_summary, plot_detail)
    print(f"\nSaved {FIGURES / 'negative_marker.png'} and {FIGURES / 'negative_marker_pairs.png'}")

    # ---------------------------------------------------- calibrated figure
    fig2, (ax_d, ax_e) = plt.subplots(1, 2, figsize=(28, 20))

    order_cal = plot_summary.sort_values("tier1_violation_rate_calibrated", ascending=True)
    y = np.arange(len(order_cal))
    colors_cal = [METHOD_COLORS.get(k, "#999999") for k in order_cal["method_key"]]
    ax_d.barh(y - 0.2, order_cal["tier1_violation_rate"] * 100,
              height=0.4, color=colors_cal, alpha=0.4, label="Flat (>=2 counts)")
    ax_d.barh(y + 0.2, order_cal["tier1_violation_rate_calibrated"] * 100,
              height=0.4, color=colors_cal, label="Calibrated (per-gene background)")
    ax_d.set_yticks(y)
    ax_d.set_yticklabels(order_cal["method"])
    ax_d.set_xlabel("Cells with Tier 1 violation (%)")
    ax_d.set_title("Flat vs. calibrated threshold", fontweight="bold")
    ax_d.legend(loc="lower right", fontsize=10)

    thresh_order = thresholds_df.sort_values("threshold", ascending=True)
    gene_colors = [
        CELLTYPE_COLORS.get(ct, "#999999")
        for ct in thresh_order["expected_cell_type"]
    ]
    ax_e.barh(range(len(thresh_order)), thresh_order["threshold"], color=gene_colors)
    ax_e.axvline(MIN_COUNTS, color="black", linestyle="--", linewidth=1,
                 label=f"Flat threshold (={MIN_COUNTS})")
    ax_e.set_yticks(range(len(thresh_order)))
    ax_e.set_yticklabels(thresh_order["gene"])
    ax_e.set_xlabel(f"Calibrated threshold (p{BACKGROUND_PCT:g} of background counts)")
    ax_e.set_title("Per-gene calibrated threshold", fontweight="bold")
    ax_e.legend(loc="lower right", fontsize=10)

    fig2.suptitle(
        "Negative marker analysis: per-gene calibrated threshold vs. flat cutoff",
        fontweight="bold",
    )
    fig2.tight_layout(rect=(0, 0, 1, 0.94))
    fig2.savefig(FIGURES / "negative_marker_calibrated.png", dpi=200, bbox_inches="tight")
    plt.close(fig2)
    print(f"Saved {FIGURES / 'negative_marker_calibrated.png'}")


if __name__ == "__main__":
    main()
