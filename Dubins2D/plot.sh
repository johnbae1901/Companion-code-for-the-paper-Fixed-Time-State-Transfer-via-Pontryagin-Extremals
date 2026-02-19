#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./run_plotter.sh <case_dir> [Chen2023|matlab|both|setup] [out_path]
#
# Examples:
#   ./run_plotter.sh out_random/log/case_R1 Chen2023
#   ./run_plotter.sh out_random/log/case_R1 setup  (Plots only targets/arrows)
#   ./run_plotter.sh out_random/log/case_R1 matlab out_random/log/case_R1/matlab/case_R1_plot.pdf

# CASE_DIR="${1:-/Users/johnbae/Desktop/3D_curve_paper/chen2023/out_random/log/case_R1}"
CASE_DIR="${1:-out_random/log/case_R1}"
# SOURCE="${2:-setup}"
SOURCE="${2:-both}"
OUT_PATH="${3:-}"

if [[ -z "$CASE_DIR" ]]; then
  echo "usage: $0 <case_dir> [Chen2023|matlab|both|setup] [out_path]" >&2
  exit 2
fi

base="$(basename "$CASE_DIR")"
if [[ "$base" == case_* ]]; then
  CASE_NAME="${base#case_}"
else
  CASE_NAME="$base"
fi

pick_mat_path() {
  local src="$1"
  local p1=""
  local p2=""
  if [[ "$src" == "Chen2023" ]]; then
    p1="$CASE_DIR/Chen2023/case_${CASE_NAME}_results_py.mat"
    p2="$CASE_DIR/case_${CASE_NAME}_results_py.mat"  # legacy
  else
    p1="$CASE_DIR/matlab/case_${CASE_NAME}_results_mat.mat"
    p2="$CASE_DIR/case_${CASE_NAME}_results_mat.mat" # legacy
  fi
  if [[ -f "$p1" ]]; then
    echo "$p1"; return 0
  fi
  if [[ -f "$p2" ]]; then
    echo "$p2"; return 0
  fi
  echo ""; return 1
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY_PLOTTER="$SCRIPT_DIR/plotter.py"

run_one() {
  local src="$1"
  local mat_file
  
  if [[ "$src" == "setup" ]]; then
    # Try finding any valid mat file, prefer matlab
    mat_file="$(pick_mat_path "matlab")" || true
    if [[ -z "$mat_file" ]]; then
        mat_file="$(pick_mat_path "Chen2023")" || true
    fi
  else
    mat_file="$(pick_mat_path "$src")" || true
  fi

  if [[ -z "$mat_file" ]]; then
    echo "MAT file not found under: $CASE_DIR" >&2
    return 1
  fi

  local out
  local extra_flags=""

  if [[ "$src" == "setup" ]]; then
    extra_flags="--empty"
    if [[ -n "$OUT_PATH" ]]; then
        out="$OUT_PATH"
    else
        # Default name for setup plot
        out="$CASE_DIR/case_${CASE_NAME}_setup_plot.pdf"
    fi
  else
    if [[ -n "$OUT_PATH" && "$SOURCE" != "both" ]]; then
      out="$OUT_PATH"
    else
      out="$(dirname "$mat_file")/case_${CASE_NAME}_${src}_plot.pdf"
    fi
  fi

  echo "Running plotter on $mat_file -> $out"
  python3 "$PY_PLOTTER" --mat "$mat_file" --out "$out" --dpi 600 $extra_flags
  echo "Saved plot: $out"
}

if [[ "$SOURCE" == "Chen2023" || "$SOURCE" == "matlab" ]]; then
  run_one "$SOURCE"
elif [[ "$SOURCE" == "setup" ]]; then
  run_one "setup"
elif [[ "$SOURCE" == "both" ]]; then
  run_one Chen2023
  run_one matlab
else
  echo "source must be Chen2023, matlab, setup, or both (got: $SOURCE)" >&2
  exit 2
fi