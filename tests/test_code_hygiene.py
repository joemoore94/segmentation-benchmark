"""Static code-hygiene checks that catch common maintenance hazards.

These tests scan the source and script files for patterns that have caused
bugs or dead code in the past. They're pure AST/regex over source text — no
imports of segan/segimg/segcore or their dependencies — so they run in any
one of the repo's conda envs without needing the other two installed:

- Magic numbers that should be shared constants
- sys.path hacks that bypass the installed package
- Unused imports
- Invalid NDArray type parameters
- Scripts that are strict subsets of more general scripts
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC_DIRS = [ROOT / "src" / "segan", ROOT / "src" / "segimg", ROOT / "src" / "segcore"]
SCRIPTS_DIR = ROOT / "scripts"

ALL_PY = sorted(
    p for src in SRC_DIRS for p in src.rglob("*.py")
) + sorted(SCRIPTS_DIR.rglob("*.py"))


def _read(p: Path) -> str:
    return p.read_text(encoding="utf-8")


# ── Magic number duplication ──────────────────────────────────────────────

def test_total_transcripts_not_hardcoded_outside_constants():
    """The ROI transcript count must only appear in constants.py."""
    pattern = re.compile(r"\b3[_,]?392[_,]?051\b")
    violations = []
    for p in ALL_PY:
        if p.name == "constants.py":
            continue
        for i, line in enumerate(_read(p).splitlines(), 1):
            if pattern.search(line) and not line.lstrip().startswith("#"):
                violations.append(f"{p.relative_to(ROOT)}:{i}")
    assert violations == [], (
        f"Hardcoded transcript count found outside constants.py:\n"
        + "\n".join(f"  {v}" for v in violations)
    )


# ── sys.path hacks ───────────────────────────────────────────────────────

def test_no_sys_path_insert():
    """Scripts should import from the installed package, not hack sys.path."""
    pattern = re.compile(r"sys\.path\.(insert|append)\(")
    violations = []
    for p in ALL_PY:
        for i, line in enumerate(_read(p).splitlines(), 1):
            if pattern.search(line) and not line.lstrip().startswith("#"):
                violations.append(f"{p.relative_to(ROOT)}:{i}")
    assert violations == [], (
        f"sys.path manipulation found (use pip install -e . instead):\n"
        + "\n".join(f"  {v}" for v in violations)
    )


# ── Invalid NDArray type parameters ──────────────────────────────────────

def test_no_ndarray_np_number():
    """NDArray[np.number] is invalid — use np.floating, np.integer, etc."""
    pattern = re.compile(r"NDArray\[np\.number\]")
    violations = []
    for p in ALL_PY:
        for i, line in enumerate(_read(p).splitlines(), 1):
            if pattern.search(line):
                violations.append(f"{p.relative_to(ROOT)}:{i}")
    assert violations == [], (
        f"Invalid NDArray[np.number] annotation (use np.floating or np.integer):\n"
        + "\n".join(f"  {v}" for v in violations)
    )


# ── Unused imports ────────────────────────────────────────────────────────

def _find_unused_imports(filepath: Path) -> list[str]:
    """Return list of 'name (line N)' for imports whose names aren't used."""
    source = _read(filepath)
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return []

    imports: list[tuple[str, int]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                name = alias.asname or alias.name.split(".")[0]
                imports.append((name, node.lineno))
        elif isinstance(node, ast.ImportFrom):
            if node.module == "__future__":
                continue
            for alias in node.names:
                name = alias.asname or alias.name
                imports.append((name, node.lineno))

    unused = []
    for name, lineno in imports:
        if name.startswith("_"):
            continue
        count = len(re.findall(rf"\b{re.escape(name)}\b", source))
        if count <= 1:
            unused.append(f"{name} (line {lineno})")
    return unused


def test_no_unused_imports():
    """Every imported name should be referenced at least once beyond the import."""
    violations = {}
    for p in ALL_PY:
        unused = _find_unused_imports(p)
        if unused:
            violations[str(p.relative_to(ROOT))] = unused
    assert violations == {}, (
        "Unused imports found:\n"
        + "\n".join(
            f"  {f}: {', '.join(names)}" for f, names in violations.items()
        )
    )


# ── Redundant / superseded scripts ────────────────────────────────────────

def test_no_superseded_scripts():
    """Scripts that have been replaced by a more general version should not exist."""
    superseded = {
        # segan
        "run_comparison_he_anchor.py": "run_comparison.py (--anchor he)",
        "run_mesmer_comparison.py": "run_comparison.py (--anchor 10x --methods mesmer)",
        "run_voronoi_mesmer_comparison.py": "run_comparison.py (--anchor 10x --methods voronoi_mesmer)",
        "run_candidate_comparison.py": "run_comparison.py (--anchor 10x)",
        "run_comparison_new_methods.py": "run_comparison.py (--anchor 10x)",
        "run_tangent_deviation.py": "compute_celltype_centroid_distances.py",
        # segimg
        "add_cellpose_prior.py": "add_nuclear_prior.py",
        "tile_baysor_transcripts.py": "tile_transcripts.py (--variant plain)",
        "tile_baysor_prior_transcripts.py": "tile_transcripts.py (--variant prior)",
        "tile_nuclear_prior_transcripts.py": "tile_transcripts.py (--variant nuclear_prior)",
        "build_expanded_adatas.py": "build_expanded_masks.py (mask-only; quantification lives in segcore)",
        "build_missing_factorial_adatas.py": "build_expanded_masks.py / run_watershed.py (mask-only)",
        "run_watershed_expansion.py": "run_watershed.py",
        # segcore
        "build_baysor_adata.py": "build_baysor_spatialdata.py (--variant plain)",
        "build_baysor_prior_adata.py": "build_baysor_spatialdata.py (--variant prior)",
        "build_baysor_conf_adata.py": "build_baysor_spatialdata.py (--variant conf)",
        "build_baysor_nuclear_prior_adata.py": "build_baysor_spatialdata.py (--variant nuclear_prior)",
        "build_mesmer_adata.py": "quantify_nuclear_masks.py (duplicated quantify_masks.py's Mesmer case exactly)",
        "quantify_masks.py": "quantify_nuclear_masks.py (generalized over 4 detectors, incl. 10x Ranger)",
        "build_expanded_spatialdata.py": "build_expansion_spatialdata.py (--variant expanded)",
        "build_watershed_spatialdata.py": "build_expansion_spatialdata.py (--variant watershed)",
    }
    for old, replacement in superseded.items():
        matches = list(SCRIPTS_DIR.rglob(old))
        assert not matches, (
            f"scripts/{old} is superseded by {replacement} — delete it"
        )
