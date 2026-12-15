#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
export PYTHONPATH="$base/static-all-mirror-roundoff-v1:$base/stored-inverse-defect-v1:$base/individual-age-roots-pilot-v1:$base/gauss48-eight-row-roundoff-v1:$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-batch-roundoff-v1:$base/gauss48-roundoff-bridge-v1:$base/grouped-age-remainder-pilot-v1:$base/closed-edge-reuse-pilot-v1:$base/near-far-original-rows-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
if [[ ${3:-} == --batch ]]; then
  exec python3 -B -O "$run/adaptive_batch.py" "$repo" "$2" "${@:4}"
fi
python3 -B -O "$run/adaptive_dynamic.py" "$repo" "$2" "${@:3}"
