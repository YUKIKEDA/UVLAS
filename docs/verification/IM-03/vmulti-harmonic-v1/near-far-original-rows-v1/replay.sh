#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
matrix=$1
out=$(mktemp -d)
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/grouped-age-remainder-pilot-v1:$base/closed-edge-reuse-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/check_replay.py" verify "$repo"
python3 -B -O "$run/near_far_rows.py" "$repo" "$matrix" "$out/rows" pilot > "$out/pilot.json" 2> "$out/pilot.log"
python3 -B -O "$run/near_far_rows.py" "$repo" "$matrix" "$out/rows" eight > "$out/eight.json" 2> "$out/eight.log"
python3 -B -O "$run/subdivision_tally.py" "$repo" > "$out/subdivision-tally.json"
python3 -B -O "$run/check_replay.py" compare "$out"
