"""Cross-benchmark synthesis figures: what the three-anchor design actually
shows, made visible instead of stated in prose.

Four figures, each replacing or supplementing a piece of the README that
previously required reading a table of numbers to appreciate:

1. Rank bump chart -- a curated method's rank flips depending on which
   anchor (B1/B2/B3) you trust. The project's central finding, as a picture.
2. B2-vs-B3 scatter -- the "three tiers" and orthogonality between the H&E
   and scRNA-seq anchors, as a picture instead of "the B2xB3 space."
3. Detector x expansion heatmap -- the factorial design's actual result
   (detection quality separable from, and more consistent than, expansion
   strategy) for the 4x4 grid with complete B1 data (nuclear-only excluded,
   as it is throughout the rest of the analysis; Watershed x CellPose was
   never run).
4. Annotated method scorecard -- a 9-method x 4-metric summary (former
   README table), recolored so "high on one anchor, low on another" is
   visible at a glance instead of requiring a column-by-column read. Unlike
   figures 1-2, this one doesn't compare anchors to each other -- it's a
   per-method readout, so it's titled and captioned as a scorecard rather
   than a "cross-benchmark" figure to avoid implying otherwise.

Reads:  results/tables/cross_benchmark_synthesis.csv (see make_synthesis_data.py;
        the *source* table genuinely synthesizes all three anchors together,
        even though only figures 1-2 below compare anchors to each other)
Writes: results/figures/synthesis_rank_bump.png
        results/figures/synthesis_b2_b3_scatter.png
        results/figures/synthesis_factorial_heatmap.png
        results/figures/synthesis_method_scorecard.png

Usage::

    conda run -n segan python scripts/make_synthesis_figures.py
"""

from __future__ import annotations

from pathlib import Path
from typing import cast

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text

from segbench.segan.style import apply_style, family_shades, spread_labels

TABLES_DIR = Path("results/tables")
FIGURES_DIR = Path("results/figures")
DPI = 200

# One base hue per family/group -- shared by fig_rank_bump and
# fig_b2_b3_scatter, both of which then call family_shades() to give each
# individual member of a group its own shade of that group's hue (rather
# than either four arbitrary hues with no per-member distinction, or one
# hue for everything with no per-group distinction).
COARSE_COLORS = {
    "Nuclear-seeded expansion": "#2a78d6",
    "Whole-cell NN":            "#008300",
    "Baysor PSC sweep":         "#e87ba4",
    "10x native (reference)":   "#52514e",
}

DETECTOR_LABELS = {"cellpose": "CellPose", "stardist": "StarDist",
                    "mesmer": "Mesmer", "10x_ranger": "10x Ranger"}
EXPANSION_ORDER = ["voronoi", "exp10um", "exp20um", "watershed"]
EXPANSION_LABELS = {"voronoi": "Voronoi", "exp10um": "Geometric 10µm",
                     "exp20um": "Geometric 20µm", "watershed": "Watershed"}


def load() -> pd.DataFrame:
    return pd.read_csv(TABLES_DIR / "cross_benchmark_synthesis.csv", index_col="method_key")


def _rank(series: pd.Series, ascending: bool) -> pd.Series:
    """Rank 1 = best, computed over every method that has this metric."""
    return series.rank(ascending=ascending, method="min")


def fig_rank_bump(df: pd.DataFrame) -> None:
    apply_style()
    ranks = pd.DataFrame({
        "B1": _rank(df["b1_ari"], ascending=False),
        "B2": _rank(df["b2_ari"], ascending=False),
        "B3": _rank(df["b3_dist"], ascending=True),
    })

    # Curated subset for legibility -- ranks above are computed over all 28-29
    # methods regardless of which lines are drawn. Same 9 "headline" methods
    # used throughout the README (cross-benchmark table/heatmap) so a method
    # means the same specific variant in every figure -- in particular
    # Baysor (CP prior 1.0), not a different PSC setting.
    highlight = [
        "10x_native", "voronoi_mesmer", "watershed_10x",
        "cellpose_cyto3_density", "mesmer_wholecell_density",
        "10x_ranger_exp20um", "baysor_mesmer_prior_c10", "baysor_prior_c10",
        "cellpose_cyto3",
    ]
    highlight = [k for k in highlight if not pd.isna(df.loc[k, "b2_ari"])]

    # Each group's members get distinct shades of that group's hue (e.g. the
    # two highlighted Baysor lines are both pink but not the same pink)
    # rather than one flat color per group -- see family_shades().
    line_color: dict[str, str] = {}
    for group in COARSE_COLORS:
        members = [k for k in highlight if str(df.loc[k, "coarse_group"]) == group]
        for key, shade in zip(members, family_shades(COARSE_COLORS[group], len(members))):
            line_color[key] = shade

    fig, ax = plt.subplots(figsize=(17.5, 12))
    xs = [0, 2.1, 4.2]
    for key in highlight:
        ys = ranks.loc[key].to_numpy()
        color = line_color[key]
        ax.plot(xs, ys, color=color, linewidth=2.5, marker="o", markersize=9,
                zorder=3, solid_capstyle="round")

    # All labels live in a single right-margin column instead of splitting
    # across both ends -- B1 ranks are still exact and readable directly off
    # the y-axis now that B1 sits flush against it (see below), so a
    # separate left-side label would just repeat that number.
    min_gap = 1.6
    right_y = spread_labels(
        highlight, {k: cast(float, ranks.loc[k, "B3"]) for k in highlight}, min_gap)
    for key in highlight:
        color = line_color[key]
        label = str(df.loc[key, "label"])
        true_b1 = cast(float, ranks.loc[key, "B1"])
        true_b3 = cast(float, ranks.loc[key, "B3"])
        ax.annotate(f"{label}  ({int(true_b1)} → {int(true_b3)})", (xs[2], true_b3),
                     xytext=(xs[2] + 0.2, right_y[key]), ha="left", va="center",
                     fontsize=15, color=color, fontweight="bold",
                     arrowprops=None if right_y[key] == true_b3 else
                     dict(arrowstyle="-", color=color, lw=0.8, alpha=0.5, shrinkA=0, shrinkB=5))

    n = len(ranks)
    ax.set_xlim(-0.15, 6.85)
    ax.set_ylim(n + 1.5, -0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels(["B1", "B2", "B3"], fontweight="bold")
    ax.set_ylabel(f"Rank (1 = best, of {n} methods)")
    ax.spines[["top", "right"]].set_visible(False)
    for x in xs:
        ax.axvline(x, color="#d8d7d0", linewidth=1, zorder=0)
    ax.set_title("Method rank by reference anchor (B1, B2, B3)",
                 fontweight="bold", fontsize=22, pad=18)
    handles = [plt.Line2D([0], [0], color=c, linewidth=3, label=g)
               for g, c in COARSE_COLORS.items()]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.08),
              ncol=2, frameon=False, fontsize=15)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "synthesis_rank_bump.png", dpi=DPI, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def fig_b2_b3_scatter(df: pd.DataFrame) -> None:
    apply_style(scatter=True)
    plot_df = df.dropna(subset=["b2_ari", "b3_dist"])

    # Per-point colors: every member of a group is a shade of that group's
    # hue (family_shades()) rather than one flat color per group -- see
    # fig_rank_bump's line_color for the same treatment. Ordered by index
    # (method_key) for a deterministic, if arbitrary, assignment of shades
    # to members within each group.
    point_color: dict[str, str] = {}
    for group in COARSE_COLORS:
        members = sorted(plot_df[plot_df["coarse_group"] == group].index)
        for key, shade in zip(members, family_shades(COARSE_COLORS[group], len(members))):
            point_color[key] = shade

    fig, ax = plt.subplots(figsize=(14, 9))
    for group in COARSE_COLORS:
        sub = plot_df[plot_df["coarse_group"] == group]
        ax.scatter(sub["b2_ari"], sub["b3_dist"], s=140,
                   color=[point_color[k] for k in sub.index],
                   alpha=0.85, edgecolor="white", linewidth=1.2, label=group, zorder=3)

    # Same headline methods as the rank-bump chart and cross-benchmark
    # heatmap, minus Baysor (CP prior 1.0) -- the full PSC sweep is labeled
    # separately below instead of just its PSC=1.0 endpoint.
    callouts = [
        "10x_native", "watershed_10x", "cellpose_cyto3_density",
        "mesmer_wholecell_density", "voronoi_mesmer",
        "10x_ranger_exp20um", "cellpose_cyto3",
    ]
    texts = []
    for key in callouts:
        row = plot_df.loc[key]
        texts.append(ax.text(
            cast(float, row["b2_ari"]), cast(float, row["b3_dist"]), str(row["label"]),
            fontsize=13, fontweight="bold", color=COARSE_COLORS[str(row["coarse_group"])],
        ))
    # The PSC sweep itself (CellPose seeds, PSC 0.2/0.5/0.8/1.0) is one of
    # the project's headline findings -- label each point with its PSC value
    # rather than just the curated PSC=1.0 endpoint, so the sweep is visible
    # in this figure too, not just in the table/prose discussing it.
    psc_sweep = {
        "baysor_prior": "PSC 0.2", "baysor_prior_c05": "PSC 0.5",
        "baysor_prior_c08": "PSC 0.8", "baysor_prior_c10": "PSC 1.0",
    }
    for key, psc_label in psc_sweep.items():
        row = plot_df.loc[key]
        texts.append(ax.text(
            cast(float, row["b2_ari"]), cast(float, row["b3_dist"]), psc_label,
            fontsize=12, fontweight="bold", color=COARSE_COLORS[str(row["coarse_group"])],
        ))
    # Auto-resolve label collisions instead of hand-tuned offsets. Pass every
    # point (not just the labeled ones) as an explicit avoid-set -- without
    # it, a label could still land on an unlabeled neighbor point even where
    # it doesn't collide with another label. This plot is sparse enough
    # (unlike negative_marker.png's dense cluster) that adjust_text's
    # force-directed solver handles it well once it knows about every point
    # -- see TEST.md's lesson on this for the case where it doesn't.
    # iter_lim (not time_lim, which is adjust_text's default cutoff when
    # neither is set) makes this deterministic across reruns -- with
    # time_lim, the same inputs produced a visibly different PNG hash on
    # every run because the wall-clock budget lets a different number of
    # solver iterations complete depending on system load.
    adjust_text(
        texts, ax=ax, expand=(1.3, 1.6),
        x=plot_df["b2_ari"].to_numpy(), y=plot_df["b3_dist"].to_numpy(),
        arrowprops=dict(arrowstyle="-", color="#b5b4ad", lw=0.8),
        iter_lim=500,
    )

    ax.invert_yaxis()  # up = better on B3 too, matching "up-right = better on both"
    ax.set_xlabel("B2: ARI vs. H&E morphology (higher = better)")
    ax.set_ylabel("B3 distance (lower = better)")
    ax.set_title("Method position by H&E-anchor and scRNA-seq-anchor score",
                 fontweight="bold", fontsize=22, pad=18)
    # Explicit handles at each group's base hue rather than the auto-generated
    # ones from the scatter calls -- those would each grab an arbitrary shade
    # out of the per-point color list passed to `color=`, not a color that
    # actually represents the group. Moved to the bottom (was a right-margin
    # column) now that there's no per-point right-margin label list to share
    # that space with, unlike the rank-bump chart's legend.
    handles = [plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=c,
                          markersize=12, label=g) for g, c in COARSE_COLORS.items()]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.12),
              ncol=2, frameon=False, fontsize=14, markerscale=1.2)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "synthesis_b2_b3_scatter.png", dpi=DPI, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def fig_factorial_heatmap(df: pd.DataFrame) -> None:
    apply_style()
    detectors = list(DETECTOR_LABELS)
    grid = pd.DataFrame(index=detectors, columns=EXPANSION_ORDER, dtype=float)

    key_map = {
        ("cellpose", "voronoi"): "voronoi",
        ("stardist", "voronoi"): "voronoi_stardist",
        ("mesmer", "voronoi"): "voronoi_mesmer",
        ("10x_ranger", "voronoi"): "voronoi_10x_ranger",
        ("cellpose", "watershed"): None,  # never run
        ("stardist", "watershed"): "watershed_stardist",
        ("mesmer", "watershed"): "watershed_mesmer",
        ("10x_ranger", "watershed"): "watershed_10x",
    }
    for det in detectors:
        for exp in ("exp10um", "exp20um"):
            key_map[(det, exp)] = f"{det}_{exp}"

    for det in detectors:
        for exp in EXPANSION_ORDER:
            key = key_map[(det, exp)]
            grid.loc[det, exp] = df.loc[key, "b1_ari"] if key else np.nan

    fig, ax = plt.subplots(figsize=(11, 8))
    ax.grid(False)
    masked = np.ma.masked_invalid(grid.to_numpy())
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#e5e4de")
    im = ax.imshow(masked, cmap=cmap, vmin=0.5, vmax=0.72, aspect="auto")

    for i, det in enumerate(detectors):
        for j, exp in enumerate(EXPANSION_ORDER):
            val = cast(float, grid.loc[det, exp])
            if np.isnan(val):
                ax.text(j, i, "not run", ha="center", va="center", fontsize=13,
                        color="#8c8b85", style="italic")
            else:
                text_color = "white" if val > 0.61 else "#1a1a19"
                ax.text(j, i, f"{val:.3f}", ha="center", va="center", fontsize=17,
                        fontweight="bold", color=text_color)

    ax.set_xticks(range(len(EXPANSION_ORDER)))
    ax.set_xticklabels([EXPANSION_LABELS[e] for e in EXPANSION_ORDER], rotation=20, ha="right")
    ax.set_yticks(range(len(detectors)))
    ax.set_yticklabels([DETECTOR_LABELS[d] for d in detectors])
    ax.set_xlabel("Expansion strategy")
    ax.set_ylabel("Nuclear detector")
    ax.set_title("B1 ARI by nuclear detector and expansion strategy",
                 fontweight="bold", fontsize=20, pad=16)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("B1 ARI")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "synthesis_factorial_heatmap.png", dpi=DPI, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def fig_method_scorecard(df: pd.DataFrame) -> None:
    apply_style()
    methods = [
        "10x_native", "voronoi_mesmer", "10x_ranger_exp20um", "watershed_10x",
        "baysor_mesmer_prior_c10", "baysor_prior_c10",
        "mesmer_wholecell_density", "cellpose_cyto3_density", "cellpose_cyto3",
    ]
    cols = ["b1_ari", "b2_ari", "b3_dist", "neg_rate_pct"]
    col_labels = ["B1 ARI", "B2 ARI", "B3 dist.", "Neg. rate"]
    sub = df.loc[methods, cols]

    # Normalize each column independently to 0 (worst) - 1 (best), preserving
    # relative magnitude (not rank) so color is comparable across columns
    # with different units/ranges; B3 and neg rate are "lower is better" so
    # those two are inverted before scaling. Because this is magnitude- not
    # rank-based, near-ties (e.g. the top four B3 values, all 3.48-3.51,
    # within noise of each other per the main text) still span most of the
    # column's color range -- read the printed numbers for those, not just
    # the shade.
    norm = sub.copy()
    for c in cols:
        lo, hi = sub[c].min(), sub[c].max()
        scaled = (sub[c] - lo) / (hi - lo)
        norm[c] = 1 - scaled if c in ("b3_dist", "neg_rate_pct") else scaled

    fig, ax = plt.subplots(figsize=(13, 10))
    ax.grid(False)
    im = ax.imshow(norm.to_numpy(), cmap="Blues", vmin=0, vmax=1, aspect="auto")

    fmt = {"b1_ari": "{:.3f}", "b2_ari": "{:.3f}", "b3_dist": "{:.2f}", "neg_rate_pct": "{:.1f}%"}
    for i, m in enumerate(methods):
        for j, c in enumerate(cols):
            text_color = "white" if cast(float, norm.loc[m, c]) > 0.6 else "#1a1a19"
            ax.text(j, i, fmt[c].format(cast(float, sub.loc[m, c])), ha="center", va="center",
                     fontsize=19, fontweight="bold", color=text_color)

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(col_labels, fontsize=18, fontweight="bold")
    ax.tick_params(axis="x", length=0, pad=10)
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels([str(df.loc[m, "label"]) for m in methods], fontsize=17)
    ax.set_title("Method scorecard: B1, B2, B3, and negative-marker rate",
                 fontweight="bold", fontsize=22, pad=18)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "synthesis_method_scorecard.png", dpi=DPI, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    df = load()
    fig_rank_bump(df)
    fig_b2_b3_scatter(df)
    fig_factorial_heatmap(df)
    fig_method_scorecard(df)
    print("Wrote 4 figures to", FIGURES_DIR)


if __name__ == "__main__":
    main()
