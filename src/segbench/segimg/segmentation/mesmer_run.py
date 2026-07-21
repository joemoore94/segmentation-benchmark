"""Mesmer (DeepCell) segmentation - two independent entry points.

``run_mesmer()`` shells out to the ``vanvalenlab/deepcell-applications``
Docker image (see ``run_mesmer.sh``), which bundles pretrained model weights
and bypasses the DEEPCELL_ACCESS_TOKEN requirement added in the pip package.
Requires Docker and the current user in the ``docker`` group
(``sudo usermod -aG docker $USER``). Its ``run_mesmer.sh`` never passes a
membrane image, so this path is nuclear-only regardless of ``membrane_file``.

``run_mesmer_inprocess()`` calls ``deepcell.applications.Mesmer`` directly in
the ``mesmer`` conda env (DeepCell pins TensorFlow 2.8, which is assumed --
not verified -- to conflict with the PyTorch-based ``segan`` env; StarDist
was folded into ``mesmer`` alongside Mesmer after verifying that specific
pairing works, see TEST.md, but PyTorch+TensorFlow-2.8 coexistence was never
tested). This is the path used whenever a real membrane channel is needed
(whole-cell eosin/density), since the Docker CLI wrapper above has no way to
pass one through.
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import cast

import numpy as np
from numpy.typing import NDArray

from segbench.segimg.io import PIXEL_SIZE

_SCRIPT = Path(__file__).resolve().parents[4] / "scripts" / "run_mesmer.sh"


def run_mesmer(
    data_dir: Path,
    nuclear_file: str,
    output_dir: str,
    compartment: str = "nuclear",
    image_mpp: float = PIXEL_SIZE,
    membrane_file: str | None = None,
) -> Path:
    """Segment cells with Mesmer via the deepcell-applications Docker image.

    ``nuclear_file``, ``membrane_file``, and ``output_dir`` are paths relative
    to ``data_dir``. ``compartment`` defaults to ``"nuclear"`` since our
    ``morphology_focus`` image is DAPI-only (no membrane channel).
    ``membrane_file`` is accepted for API compatibility but ignored (Mesmer
    fills the membrane channel with zeros when only a nuclear image is given).

    Returns ``data_dir / output_dir``, where the script writes ``mask.tif``.
    """
    subprocess.run(
        ["bash", str(_SCRIPT), str(data_dir), nuclear_file, output_dir,
         compartment, str(image_mpp)],
        check=True,
    )
    return data_dir / output_dir


def run_mesmer_inprocess(
    nuclear: NDArray[np.floating],
    membrane: NDArray[np.floating],
    compartment: str,
    image_mpp: float = PIXEL_SIZE,
) -> NDArray[np.int32]:
    """Segment cells with Mesmer in-process (``mesmer`` conda env, no Docker).

    ``nuclear``/``membrane`` are 2D float arrays, same shape. Used by both
    ``scripts/run_mesmer.py`` (nuclear-only or a real membrane) and
    ``scripts/run_mesmer_wholecell.py`` (eosin/density membrane) - the two
    previously duplicated the ``Mesmer()``/``app.predict()`` call inline.
    """
    from deepcell.applications import Mesmer

    image = np.stack([nuclear, membrane], axis=-1)[np.newaxis, ...]  # (1, H, W, 2)
    app = Mesmer()
    labels = app.predict(image, image_mpp=image_mpp, compartment=compartment)
    return cast(NDArray[np.int32], labels[0, ..., 0].astype(np.int32))
