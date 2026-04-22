#!/usr/bin/env bash
# run_fe_runs.sh — OpenRadioss FE verification runs (Stage 10E)
#
# Prerequisites:
#   1. OpenRadioss installed at OR_ROOT (set below or via env var)
#   2. Windows: use Git Bash or WSL; Linux: native bash
#
# Usage:
#   export OR_ROOT=/path/to/OpenRadioss
#   bash code/fe_confirmation/run_fe_runs.sh

set -euo pipefail

OR_ROOT=${OR_ROOT:-""}
if [ -z "$OR_ROOT" ]; then
  echo "ERROR: Set OR_ROOT to your OpenRadioss installation directory."
  echo "  export OR_ROOT=/path/to/OpenRadioss"
  exit 1
fi

STARTER="${OR_ROOT}/exec/starter_win64.exe"
ENGINE="${OR_ROOT}/exec/engine_win64.exe"
TH_TO_CSV="${OR_ROOT}/exec/th_to_csv_win64.exe"

export OPENRADIOSS_PATH="${OR_ROOT}"
export RAD_CFG_PATH="${OR_ROOT}/hm_cfg_files"
export RAD_H3D_PATH="${OR_ROOT}/extlib/h3d/lib/win64"
export KMP_STACKSIZE="400m"
export OMP_NUM_THREADS="4"

RUNS_DIR="$(dirname "$0")/fe_runs"

for run_dir in "${RUNS_DIR}"/run0*/; do
  prefix=$(ls "${run_dir}"/*_0000.rad 2>/dev/null | head -1)
  prefix="${prefix%_0000.rad}"
  prefix=$(basename "${prefix}")
  echo "==> Running ${prefix} in ${run_dir}"

  "${STARTER}" -i "${run_dir}/${prefix}_0000.rad" -nt 4
  "${ENGINE}"  -i "${run_dir}/${prefix}_0001.rad"
  "${TH_TO_CSV}" "${run_dir}/${prefix}T01"

  echo "    Done: ${prefix}"
done

echo ""
echo "FE runs complete. CSVs written to each run directory."
echo "Run code/fe_confirmation/postprocess_fe.py to extract stress-strain curves."
