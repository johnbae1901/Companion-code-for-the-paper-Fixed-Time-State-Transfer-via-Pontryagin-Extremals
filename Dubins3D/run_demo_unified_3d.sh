#!/usr/bin/env bash
set -euo pipefail

# Run the Unified 3D multi-agent demo (9 combinations)
# Matches configuration of the CSCCSC random tetrahedron demo.
#
# Usage:
#   ./run_demo_unified_3d.sh [CASE_NAME] [N|auto] [L_total] [formation_mode]

RADIUS="1"
XYZ_MIN="-3"
XYZ_MAX="3"
SEED="1" # 1, 2, 3 for paper figures

CASE_NAME="${1:-$SEED}"
N="${2:-auto}"
L_TOTAL="${3:-10}"       # Default Length 10 (same as CSCCSC demo)
FORMATION_MODE="${4:-vertices_and_edges}" # Default to 10 vehicles
FORMATION_SIDE="8"
TERMINALDIRFREE="false"

OUT_ROOT="out_unified_random/log"

# Ensure we run from the directory containing this script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# If N is 'auto', infer it from the formation mode.
if [[ "${N}" == "auto" ]]; then
  case "${FORMATION_MODE}" in
    edge_midpoints) N_NUM=6 ;;
    vertices)       N_NUM=4 ;;
    vertices_and_edges|vertices_edges|all) N_NUM=10 ;;
    *)
      N_NUM=0 # Let MATLAB defaults handle or fail
      ;;
  esac
else
  N_NUM="${N}"
fi

echo "Running Unified 3D Solver for ${N_NUM} vehicles (Mode: ${FORMATION_MODE})..."

MATLAB_CMD="addpath(genpath(pwd)); demo_run_unified_3d_multivehicle('${OUT_ROOT}','${CASE_NAME}',${N_NUM},${L_TOTAL},${RADIUS},${XYZ_MIN},${XYZ_MAX},${SEED},'${FORMATION_MODE}',${FORMATION_SIDE},${TERMINALDIRFREE});"

echo "[RUN] matlab -batch \"${MATLAB_CMD}\""
matlab -batch "$MATLAB_CMD"

echo "Done."
echo "To plot the result, run:"
echo "./run_plot_csccsc_3d.sh ${OUT_ROOT}/case_${CASE_NAME}/case_${CASE_NAME}_results_3d.mat"