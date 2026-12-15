#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
export PYTHONPATH="$base/static-near-box-roundoff-v1:$base/gauss48-eight-row-roundoff-v1:$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-batch-roundoff-v1:$base/gauss48-roundoff-bridge-v1:$base/grouped-age-remainder-pilot-v1:$base/closed-edge-reuse-pilot-v1:$base/near-far-original-rows-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/static_full_row.py" "$repo" "$2"
