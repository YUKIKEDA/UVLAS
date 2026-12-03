#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
res=$(mktemp)
trap 'rm -f "$res"' EXIT
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH="$base/individual-age-roots-pilot-v1:$base/grouped-age-remainder-pilot-v1:$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-roundoff-bridge-v1${PYTHONPATH:+:$PYTHONPATH}"
python3 -B -O "$run/batch_bridge.py" "$repo" "$2" > "$res"
python3 -B - "$run/pilot.json" "$res" <<'PY'
import json
import sys

def stable_result(path):
    with open(path) as stream:
        result = json.load(stream)
    return {key: value for key, value in result.items() if not key.startswith("elapsed")}

if stable_result(sys.argv[1]) != stable_result(sys.argv[2]):
    raise SystemExit("Changed numeric evidence")
print("Reproduced the finite bridge, frozen trace and omission control")
PY
