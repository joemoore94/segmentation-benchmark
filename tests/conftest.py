"""Skip test files whose stage-specific dependencies aren't installed in the current env.

tests/ is flat (no per-stage subfolders) even though the three stages
(segimg/segcore/segan) each need a different conda env. Without this hook,
running `pytest` from e.g. the segcore env would still try to *collect*
test_cellpose_run.py, which imports cellpose at module scope — an
ImportError during collection, not a normal test failure. Skipping collection
entirely for files whose required imports are missing lets a bare
`conda run -n <env> python -m pytest` work from any of the three envs.

Each entry lists the *actual* top-level imports the file's own source (or
whatever it imports from src/segbench) needs — checked with importlib rather
than assumed from which stage "owns" the file, since envs share some
dependencies incidentally (e.g. segimg installs scanpy only for
`sc.read_10x_h5`, but not the igraph/leidenalg backend segan's clustering
needs — a coarser "does this file's stage's headline package import" check
missed that gap and let two segan clustering tests get collected, and fail,
under the segimg env).
"""

from __future__ import annotations

import importlib.util

_REQUIRES = {
    # segbench.segimg.io imports pyvips + scanpy at module scope.
    "test_io.py": ["pyvips", "scanpy"],
    "test_cellpose_run.py": ["cellpose"],
    # imports mesmer_run (-> segbench.segimg.io -> pyvips/scanpy); the
    # stardist_run/baysor_run wrappers it also covers need nothing extra.
    "test_segmentation_wrappers.py": ["pyvips", "scanpy"],
    "test_build.py": ["spatialdata"],
    "test_quantify.py": ["skimage"],
    # compare.py imports scanpy unconditionally; sc.tl.leiden(flavor="igraph")
    # additionally needs python-igraph specifically (not just scanpy).
    "test_compare.py": ["scanpy", "igraph"],
    "test_figure_clarity.py": ["PIL"],
    # test_spatial.py (numpy/pandas/anndata/scipy only) and
    # test_code_hygiene.py (no imports) aren't listed: nothing to gate.
}


def _importable(module_name: str) -> bool:
    try:
        return importlib.util.find_spec(module_name) is not None
    except ModuleNotFoundError:
        # find_spec raises (rather than returning None) for a dotted name
        # whose parent package isn't importable either.
        return False


def pytest_ignore_collect(collection_path, config):
    required = _REQUIRES.get(collection_path.name)
    if required is not None and not all(_importable(m) for m in required):
        return True
    return None
