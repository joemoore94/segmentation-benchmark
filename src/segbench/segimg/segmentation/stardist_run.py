"""StarDist segmentation wrapper, run in the ``mesmer`` conda env.

StarDist depends on TensorFlow, which conflicts with the PyTorch-based
``segimg``/``segan`` stack, so StarDist runs in the ``mesmer`` conda env
(deepcell's ``tensorflow~=2.8.0`` pin turned out to satisfy StarDist too —
verified by re-running StarDist through it and diffing the resulting mask
pixel-for-pixel against the one produced under StarDist's former standalone
env: identical foreground, identical per-cell areas, see TEST.md), via
``conda run -n mesmer python scripts/run_stardist.py``.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[4] / "scripts" / "run_stardist.py"
_CONDA_ENV = "mesmer"


def run_stardist(
    data_dir: Path,
    nuclear_file: str,
    output_dir: str,
    model_name: str = "2D_versatile_fluo",
) -> Path:
    """Segment nuclei with StarDist, run via ``conda run -n mesmer``.

    ``nuclear_file`` and ``output_dir`` are paths relative to ``data_dir``.
    ``model_name`` is a StarDist2D pretrained model name, default
    ``"2D_versatile_fluo"`` (suited to DAPI/fluorescence nuclear images).

    Returns ``data_dir / output_dir``, where ``scripts/run_stardist.py``
    writes the predicted label mask (``mask.tif``).
    """
    args = [
        "conda", "run", "-n", _CONDA_ENV, "python", str(_SCRIPT),
        str(data_dir), nuclear_file, output_dir, model_name,
    ]
    subprocess.run(args, check=True)
    return data_dir / output_dir
