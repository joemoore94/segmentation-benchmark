"""Automated clarity checks for every figure committed under results/figures/.

This is a coarse safety net (see segan.figure_qa) — it catches clipped
labels, blank renders, and undersized exports, but does not substitute for
actually looking at a figure. See TEST.md for the full plot-review workflow.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from segbench.segan.figure_qa import check_saved_figure

ROOT = Path(__file__).resolve().parent.parent
FIGURES_DIR = ROOT / "results" / "figures"
FIGURES = sorted(FIGURES_DIR.rglob("*.png"))


@pytest.mark.skipif(not FIGURES, reason="no generated figures found under results/figures/")
@pytest.mark.parametrize("path", FIGURES, ids=lambda p: str(p.relative_to(ROOT)))
def test_figure_has_no_obvious_clarity_issues(path: Path) -> None:
    issues = check_saved_figure(path)
    assert issues == [], f"{path.relative_to(ROOT)}: " + "; ".join(issues)
