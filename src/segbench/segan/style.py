"""Shared figure style for all segmentation-benchmark plots.

Import and call ``apply_style()`` at the top of every figure script instead of
calling ``sns.set_theme()`` directly.  This ensures every figure uses the same
fonts, sizes, and background regardless of which script produced it.
"""

from __future__ import annotations

import colorsys

import matplotlib as mpl
import seaborn as sns
from matplotlib.colors import to_hex, to_rgb


def family_shades(base_hex: str, n: int) -> list[str]:
    """n distinct shades of one hue, lightest to darkest.

    For plots where color first encodes a family/group (one hue per group)
    and then needs to distinguish individual members within that group --
    e.g. every Baysor PSC-sweep point should read as "blue" at a glance, but
    each PSC value still needs its own swatch. Varies HLS lightness around
    the base color's own lightness rather than a fixed range, so a dark base
    hue (e.g. near-black "reference" gray) still produces a visible spread
    instead of clipping at the dark end. The +/-0.15 spread (was +/-0.30) is
    deliberately narrow: at n=2 the two shades sit at l_lo/l_hi exactly, so a
    wider spread reads as two unrelated colors (e.g. near-black vs. neon
    green) rather than a dark/light pair of the same hue -- see TEST.md.
    """
    if n <= 1:
        return [base_hex]
    h, l, s = colorsys.rgb_to_hls(*to_rgb(base_hex))
    l_lo, l_hi = max(l - 0.15, 0.15), min(l + 0.15, 0.80)
    return [
        to_hex(colorsys.hls_to_rgb(h, l_lo + frac * (l_hi - l_lo), s))
        for frac in (i / (n - 1) for i in range(n))
    ]


def spread_labels(
    keys: list[str], y_of: dict[str, float], min_gap: float
) -> dict[str, float]:
    """Greedily push labels apart along y so no two are closer than min_gap,
    keeping them in the same top-to-bottom order as their true data values.

    adjustText's general force-directed solver was tried first, both for a
    single dense column (rank-bump chart) and a dense 2D scatter cluster
    (negative-marker figure) -- in both cases it either fully overlapped
    labels or resolved one collision by creating another (text pushed onto a
    neighboring point or a neighboring label). A plain sorted sweep with a
    fixed minimum gap is simpler and, unlike the general solver, provably
    correct for placing a set of labels in a single column: sort once, walk
    once, no iteration or force balancing that can regress. See TEST.md.
    """
    ordered = sorted(keys, key=lambda k: y_of[k])
    placed: dict[str, float] = {}
    prev = -float("inf")
    for k in ordered:
        y = max(y_of[k], prev + min_gap)
        placed[k] = y
        prev = y
    return placed


def apply_style(scatter: bool = False) -> None:
    """Set a consistent matplotlib/seaborn style for all figures.

    Parameters
    ----------
    scatter:
        Pass ``True`` for scatter/spatial figures (UMAP, tissue maps) where a
        grid background is distracting.  All other figures use ``whitegrid``.
    """
    style = "white" if scatter else "whitegrid"
    sns.set_theme(style=style, context="talk", font_scale=1.6)
    mpl.rcParams.update({
        "axes.titlesize":       26,
        "axes.labelsize":       24,
        "axes.titlepad":        14,
        "xtick.labelsize":      20,
        "ytick.labelsize":      20,
        "legend.fontsize":      20,
        "legend.title_fontsize": 20,
        "figure.titlesize":     28,
        "font.size":            20,
    })
