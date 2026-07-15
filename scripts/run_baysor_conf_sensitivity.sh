#!/usr/bin/env bash
# Run Baysor with prior_segmentation_confidence = 0.5, 0.8, and 1.0 on the
# same 4 tiles and transcript files used for the confidence=0.2 baseline.
# Creates baysor_prior_c05_tiles/, baysor_prior_c08_tiles/, and
# baysor_prior_c10_tiles/, each with the manifest.json from
# baysor_prior_tiles/ and 4 Baysor output subdirs.
#
# Usage: bash scripts/run_baysor_conf_sensitivity.sh
#        (run from repo root, no arguments)

set -euo pipefail

ROI_DIR="data/processed/roi"
SRC_TILES="${ROI_DIR}/baysor_prior_tiles"

for CONF_LABEL in c05 c08 c10; do
    if [[ "${CONF_LABEL}" == "c05" ]]; then
        CONFIG="configs/baysor_prior_config_c05.toml"
    elif [[ "${CONF_LABEL}" == "c08" ]]; then
        CONFIG="configs/baysor_prior_config_c08.toml"
    else
        CONFIG="configs/baysor_prior_config_c10.toml"
    fi

    OUT_TILES="${ROI_DIR}/baysor_prior_${CONF_LABEL}_tiles"
    mkdir -p "${OUT_TILES}"
    cp "${SRC_TILES}/manifest.json" "${OUT_TILES}/manifest.json"

    echo "=== confidence=${CONF_LABEL}: ${CONFIG} ==="
    for TILE in x0_y0 x1_y0 x0_y1 x1_y1; do
        TRANSCRIPT_FILE="${SRC_TILES}/transcripts_${TILE}.csv"
        OUT_DIR="${OUT_TILES}/${TILE}"
        echo "  tile ${TILE} -> ${OUT_DIR}"
        bash scripts/run_baysor.sh "${TRANSCRIPT_FILE}" "${CONFIG}" "${OUT_DIR}" cellpose_prior
    done

    echo "  done: ${CONF_LABEL} (merge into a per-cell table is segcore's job)"
done

echo "all confidence runs complete"
