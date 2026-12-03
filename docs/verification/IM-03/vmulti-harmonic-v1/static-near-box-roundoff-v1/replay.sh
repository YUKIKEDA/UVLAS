#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
res=$(mktemp)
trap 'rm -f "$res"' EXIT
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
export PYTHONPATH="$base/gauss48-eight-row-roundoff-v1:$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-batch-roundoff-v1:$base/gauss48-roundoff-bridge-v1:$base/grouped-age-remainder-pilot-v1:$base/closed-edge-reuse-pilot-v1:$base/near-far-original-rows-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/static_box_bound.py" "$repo" "$2" > "$res"
python3 -B - "$run/pilot.json" "$res" <<'PY'
import json
import sys

def stable_result(path):
    with open(path) as stream:
        result = json.load(stream)
    del result["elapsed_seconds"]
    return result

if stable_result(sys.argv[1]) != stable_result(sys.argv[2]):
    raise SystemExit("Changed numeric evidence")
print("Reproduced both joint geometry bounds and all arithmetic controls")
PY
