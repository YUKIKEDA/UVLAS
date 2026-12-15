#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-roundoff-bridge-v1:$base/grouped-age-remainder-pilot-v1:$base/closed-edge-reuse-pilot-v1:$base/stored-inverse-defect-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
if [[ ${3:-} == --check-shape ]]; then
  exec python3 -B -O "$run/check_frozen_shape.py" "$repo" "$2"
fi
python3 -B -O "$run/static_sweep.py" "$repo" "$2" "${@:3}"
