#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./run_random_diskfamily.sh [N] [XMIN] [XMAX] [YMIN] [YMAX] [SEED] [NUM_CASES] [OUT_DIR] [KAPPA]
#
# Example:
#   ./run_random_diskfamily.sh 12 -5 5 -5 5 0 3 ./out_random 1.0

N="${1:-10}"
XMIN="${2:--5.0}"
XMAX="${3:-5.0}"
YMIN="${4:--5.0}"
YMAX="${5:-5.0}"
SEED="${6:-4}" # for paper: 0, 1, 4
NUM_CASES="${7:-1}"
OUT_DIR="${8:-./out_random}"
KAPPA="${9:-1.0}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# PY_SCRIPT="${SCRIPT_DIR}/elongate_and_plot.py"
PY_SCRIPT="${SCRIPT_DIR}/elongate.py"

python3 "${PY_SCRIPT}" \
  --N "${N}" \
  --x_range "${XMIN}" "${XMAX}" \
  --y_range "${YMIN}" "${YMAX}" \
  --seed "${SEED}" \
  --num_cases "${NUM_CASES}" \
  --out_dir "${OUT_DIR}" \
  --kappa "${KAPPA}" \
  --side 2.5

matlab -batch "addpath(genpath('${SCRIPT_DIR}/matlab_fsolve')); demo_run_csccsc_multivehicle_N10"