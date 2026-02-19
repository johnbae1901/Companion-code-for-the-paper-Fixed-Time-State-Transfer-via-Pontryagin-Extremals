#!/usr/bin/env bash
set -euo pipefail

# Plot-only runner for 3D CSCSC multi-agent cases.
#
# [설정] 여기서 기본 모드를 변경하세요.
# "0": 일반 모드 (궤적 표시, Legend 없음)
# "1": Setup 모드 (궤적 없음, Endpoints & Edge & 화살표만 표시, Legend 있음)
DEFAULT_SETUP_MODE="0"

MATLAB_BIN="${MATLAB_BIN:-matlab}"

SEED="1"
TERMINALDIRFREE="false"

arg1="${1:-out_unified_random/log/case_${SEED}/terminal_dir_free_${TERMINALDIRFREE}/case_${SEED}_results_3d.mat}"
if [[ -z "$arg1" ]]; then
  echo "ERROR: missing arguments" >&2
  exit 1
fi

case_name="${2:-$SEED}"

if [[ "$arg1" == *.mat ]]; then
  # Option A: Direct .mat file
  # Usage: ./script.sh path/to.mat [out.pdf] [stride] [show_fig] [setup_mode]
  case_path="$arg1"
  out_pdf="${2:-}"
  stride="${3:-5}"
  show_fig="${4:-0}"
  # 인자가 없으면 상단의 DEFAULT_SETUP_MODE를 따름
  setup_mode="${5:-$DEFAULT_SETUP_MODE}"
else
  # Option B: Root dir + case name
  # Usage: ./script.sh out_root case_name [out.pdf] [stride] [show_fig] [setup_mode]
  out_root="$1"
  out_pdf="${3:-}"
  stride="${4:-1}"
  show_fig="${5:-0}"
  # 인자가 없으면 상단의 DEFAULT_SETUP_MODE를 따름
  setup_mode="${6:-$DEFAULT_SETUP_MODE}"

  cand1="$out_root/case_${case_name}/matlab/case_${case_name}_results_3d.mat"
  cand2="$out_root/log/case_${case_name}/matlab/case_${case_name}_results_3d.mat"
  cand3="$out_root/case_${case_name}/case_${case_name}_results_3d.mat"
  cand4="$out_root/log/case_${case_name}/case_${case_name}_results_3d.mat"

  case_path=""
  for c in "$cand1" "$cand2" "$cand3" "$cand4"; do
    if [[ -f "$c" ]]; then
      case_path="$c"
      break
    fi
  done
  if [[ -z "$case_path" ]]; then
    echo "ERROR: could not find .mat for case=$case_name" >&2
    exit 1
  fi
fi

# 출력 파일명 자동 생성
if [[ -z "${out_pdf:-}" ]]; then
  # 1. 저장할 디렉토리 경로 설정 (.mat 파일 위치 기준)
  mat_dir="$(dirname "$case_path")"
  
  # 만약 .mat 파일이 'matlab'이라는 폴더 안에 있다면, 그 상위 폴더를 case 폴더로 간주
  if [[ "$(basename "$mat_dir")" == "matlab" ]]; then
      base_dir="$(dirname "$mat_dir")"
  else
      base_dir="$mat_dir"
  fi

  # 2. 파일명 & figures 폴더 설정
  if [[ "$setup_mode" == "1" ]]; then
    output_dir="out_unified_random/log"
    mkdir -p "$output_dir"
    # Setup 모드일 때
    fname="Dubins3D_formation_setup.pdf"
  else
    output_dir="${base_dir}/figures"
    mkdir -p "$output_dir"
    # 일반 모드일 때: case_name에서 숫자만 추출 (예: "U1" -> "1", "case_10" -> "10")
    seed_num=$(echo "$case_name" | tr -cd '0-9')
    fname="Dubins3D_formation_${seed_num}_${TERMINALDIRFREE}.pdf"
  fi

  out_pdf="${output_dir}/${fname}"
fi

echo "[PLOT] case_path=$case_path"
echo "[PLOT] out_pdf=$out_pdf"
echo "[PLOT] stride=$stride"
echo "[PLOT] setup_mode=$setup_mode"

mkdir -p "$(dirname "$out_pdf")"

# MATLAB으로 전달할 boolean 값 변환
if [[ "$setup_mode" == "1" ]]; then
    setup_bool="true"
else
    setup_bool="false"
fi

# MATLAB 실행
if [[ "$show_fig" == "1" ]]; then
    echo "Starting MATLAB in interactive mode..."
    "$MATLAB_BIN" -nodesktop -nosplash -r "addpath(genpath(pwd)); plotter('$case_path','$out_pdf','ShowTetrahedron',true,'ShowVectors',true,'TickStep',2,'Stride',str2double('$stride'),'dispFig',true,'Setup',$setup_bool); clear;"
else
    "$MATLAB_BIN" -batch "addpath(genpath(pwd)); plotter('$case_path','$out_pdf','ShowTetrahedron',true,'ShowVectors',true,'TickStep',2,'Stride',str2double('$stride'),'dispFig',false,'Setup',$setup_bool);"
fi