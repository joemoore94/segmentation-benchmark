"""Assemble the per-method three-anchor synthesis table used by the
cross-benchmark summary figures (make_synthesis_figures.py).

Joins B2 ARI (comparison_he_anchor_summary.csv) and B3 centroid distance
(celltype_centroid_distance_summary.csv) directly from their source tables.
B1 ARI has no single comprehensive source table -- b1_new_methods_summary.csv
only covers 9 of the 29 methods here -- so the B1 column is transcribed from
the vetted "Cross-Benchmark Synthesis" table in FULL_PROJECT.md (the 9
methods that *do* have a raw CSV cross-check exactly against that table to
3 decimals; the rest were computed the same way, just not re-exported to
their own summary file).

Reads:  results/tables/comparison_he_anchor_summary.csv
        results/tables/celltype_centroid_distance_summary.csv
        results/tables/negative_marker_summary.csv
Writes: results/tables/cross_benchmark_synthesis.csv

Usage::

    conda run -n segan python scripts/make_synthesis_data.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from segbench.segan.constants import METHOD_FAMILIES, METHOD_LABELS

TABLES_DIR = Path("results/tables")

# Transcribed from FULL_PROJECT.md's "Cross-Benchmark Synthesis" table.
# Cross-checked against results/tables/b1_new_methods_summary.csv for the 9
# methods present there -- all match to 3 decimals.
B1_ARI: dict[str, float] = {
    "cellpose_cyto3_density":       0.569,
    "mesmer_wholecell_density":     0.617,
    "cellpose_cyto3_eosin":         0.598,
    "cellpose_cyto3":               0.540,
    "mesmer_wholecell_eosin":       0.590,
    "stardist_exp10um":             0.631,
    "mesmer_exp10um":               0.670,
    "10x_ranger_exp10um":           0.691,
    "cellpose_exp10um":             0.604,
    "stardist_exp20um":             0.644,
    "mesmer_exp20um":               0.680,
    "10x_ranger_exp20um":           0.710,
    "cellpose_exp20um":             0.603,
    "watershed_10x":                0.664,
    "watershed_mesmer":             0.674,
    "watershed_stardist":           0.656,
    "voronoi_mesmer":               0.686,
    "voronoi_10x_ranger":           0.592,
    "voronoi_stardist":             0.584,
    "voronoi":                      0.630,
    "10x_native":                   1.000,
    "baysor_prior_c10":             0.501,
    "baysor_prior_c08":             0.488,
    "baysor_mesmer_prior_c10":      0.518,
    "baysor_stardist_prior_c10":    0.498,
    "baysor_10x_ranger_prior_c10":  0.530,
    "baysor_prior_c05":             0.349,
    "baysor_prior":                 0.318,
    "baysor":                       0.305,
}

# Coarser grouping for figures where 7 fine-grained families would be too
# many categories to distinguish at once (see dataviz skill: scatter/bubble
# forms cap out at 4 all-pairs-safe categorical hues). Nuclear-seeded
# expansion (Voronoi + Geometric + Watershed) is one group because B3 shows
# they land in the same reference-space band regardless of expansion
# strategy -- the finding the coarse grouping exists to make visible.
COARSE_GROUP: dict[str, str] = {
    "Voronoi": "Nuclear-seeded expansion",
    "Geometric": "Nuclear-seeded expansion",
    "Watershed": "Nuclear-seeded expansion",
    "Whole-cell NN": "Whole-cell NN",
    "Transcript-density": "Baysor PSC sweep",
    "Reference": "10x native (reference)",
}


def main() -> None:
    b2_df = pd.read_csv(TABLES_DIR / "comparison_he_anchor_summary.csv")
    b2 = b2_df.set_index("method")["ari"].rename("b2_ari")

    b3_df = pd.read_csv(TABLES_DIR / "celltype_centroid_distance_summary.csv")
    b3 = b3_df.set_index("method_key")["mean_dist"].rename("b3_dist")

    neg_df = pd.read_csv(TABLES_DIR / "negative_marker_summary.csv")
    label_to_key = {v: k for k, v in METHOD_LABELS.items()}
    neg_df["method_key"] = neg_df["method"].map(label_to_key)
    neg = neg_df.set_index("method_key")["tier1_violation_rate"].mul(100).rename("neg_rate_pct")

    rows = []
    for key, b1 in B1_ARI.items():
        family = METHOD_FAMILIES[key]
        # Split "Geometric" into 10um/20um since the two are visually distinct
        # groups in the factorial-design figure, even though B1_ARI (above)
        # doesn't need that distinction.
        if family == "Geometric":
            family = "Geometric 10um" if "10um" in key else "Geometric 20um"
        rows.append({
            "method_key": key,
            "label": METHOD_LABELS[key],
            "family": family,
            "coarse_group": COARSE_GROUP.get(METHOD_FAMILIES[key], METHOD_FAMILIES[key]),
            "b1_ari": b1,
            "b2_ari": b2.get(key),
            "b3_dist": b3.get(key),
            "neg_rate_pct": neg.get(key),
        })

    df = pd.DataFrame(rows).set_index("method_key")
    missing = df[df[["b2_ari", "b3_dist"]].isna().any(axis=1)]
    if not missing.empty:
        print(f"Warning: missing B2/B3 for {len(missing)} method(s):\n{missing[['label']]}")

    out_path = TABLES_DIR / "cross_benchmark_synthesis.csv"
    df.to_csv(out_path)
    print(f"Wrote {len(df)} methods -> {out_path}")


if __name__ == "__main__":
    main()
