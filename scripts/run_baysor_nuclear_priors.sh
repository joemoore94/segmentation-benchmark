#!/usr/bin/env bash
# Run Baysor PSC=1.0 with StarDist and Mesmer nuclear priors.
#
# Compares density-adaptive expansion (Baysor) with different nuclear
# detectors as seeds, all at PSC=1.0 (hard-locked nuclear transcripts).
# The CellPose prior already exists from run_baysor_conf_sensitivity.sh (c10 tile).
#
# Usage: bash scripts/run_baysor_nuclear_priors.sh
#        (run from repo root)

set -euo pipefail

PYTHON="/home/joe/miniforge3/envs/segimg/bin/python"
CONFIG="configs/baysor_prior_config_c10.toml"
ROI_DIR="data/processed/roi"

for METHOD in stardist mesmer; do
    PRIOR_COL="${METHOD}_prior"
    TILES_DIR="${ROI_DIR}/baysor_${METHOD}_prior_c10_tiles"

    echo ""
    echo "========================================"
    echo "  Baysor PSC=1.0 with ${METHOD} prior"
    echo "========================================"

    # Step 1: Add nuclear prior column to transcripts
    echo "  Adding ${METHOD} prior column..."
    ${PYTHON} scripts/add_nuclear_prior.py "${METHOD}"

    # Step 2: Tile transcripts
    echo "  Tiling transcripts..."
    ${PYTHON} scripts/tile_transcripts.py --variant nuclear_prior --method "${METHOD}"

    # Step 3: Run Baysor on each tile
    for TILE in x0_y0 x1_y0 x0_y1 x1_y1; do
        TRANSCRIPT_FILE="${TILES_DIR}/transcripts_${TILE}.csv"
        OUT_DIR="${TILES_DIR}/${TILE}"
        echo "  tile ${TILE} -> ${OUT_DIR}"
        bash scripts/run_baysor.sh "${TRANSCRIPT_FILE}" "${CONFIG}" "${OUT_DIR}" "${PRIOR_COL}"
    done

    echo "  done: ${METHOD} (merge into a per-cell table is segcore's job:"
    echo "  build_baysor_spatialdata.py --variant nuclear_prior --nuclear-prior-detector ${METHOD})"
done

echo ""
echo "All nuclear prior Baysor runs complete."
