"""Coarse automated clarity checks for saved figure PNGs.

Catches gross rendering failures — a label clipped off the canvas edge, a
blank render, an undersized export — that visual inspection would catch by
eye but are easy to miss across dozens of figures in a pipeline run. This is
a safety net, not a substitute for actually looking at the figure: it cannot
detect things like overlapping legend entries in the middle of a panel or
text that is technically on-canvas but illegible. See TEST.md.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PIL import Image

MIN_WIDTH_PX = 700
MIN_HEIGHT_PX = 500
BLANK_STD_THRESHOLD = 5.0
BORDER_NONWHITE_FRACTION_THRESHOLD = 0.001
WHITE_CHANNEL_MIN = 240


def check_saved_figure(path: Path) -> list[str]:
    """Return human-readable clarity issues found in a saved figure PNG.

    Empty list means no issues found. Checks are pixel-level heuristics
    against the flattened raster, not the original matplotlib object model,
    so they can only catch problems visible in the final image.
    """
    im = Image.open(path).convert("RGB")
    arr = np.asarray(im)
    height, width, _ = arr.shape
    issues = []

    if width < MIN_WIDTH_PX or height < MIN_HEIGHT_PX:
        issues.append(
            f"undersized render ({width}x{height}px, expected at least "
            f"{MIN_WIDTH_PX}x{MIN_HEIGHT_PX}px)"
        )

    std = float(arr.std())
    if std < BLANK_STD_THRESHOLD:
        issues.append(f"looks blank (pixel std={std:.1f})")

    border = np.concatenate([
        arr[0, :, :].reshape(-1, 3),
        arr[-1, :, :].reshape(-1, 3),
        arr[:, 0, :].reshape(-1, 3),
        arr[:, -1, :].reshape(-1, 3),
    ])
    frac_nonwhite = float((border.min(axis=1) < WHITE_CHANNEL_MIN).mean())
    if frac_nonwhite > BORDER_NONWHITE_FRACTION_THRESHOLD:
        issues.append(
            f"content touches the figure edge ({frac_nonwhite:.2%} of border "
            "pixels non-background) — likely a clipped label or title"
        )

    return issues
