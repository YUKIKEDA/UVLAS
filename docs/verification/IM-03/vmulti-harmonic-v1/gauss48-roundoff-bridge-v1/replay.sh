#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
out=$(mktemp -d)
matrix=$1
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/closed-edge-reuse-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/check_replay.py" "$repo"
python3 -B -O "$run/roundoff_bridge.py" "$repo" "$matrix" "$out/rows" pilot > "$out/pilot.json" 2> "$out/pilot.log"
python3 -B -O "$run/roundoff_bridge.py" "$repo" "$matrix" "$out/rows" block > "$out/block.json" 2> "$out/block.log"
python3 -B -O "$base/observable-continuous-rows-v1/observation_rows.py" select "$matrix" \
    "$out/directions.npz" > "$out/direction-selection.json"
python3 -B -O "$run/weighted_budget.py" "$out/block.json" "$out/directions.npz" \
    "$base/horizontal-joint-extension-v1/d0-m32-n128.json" > "$out/weighted-budget.json"
python3 -B -O "$run/check_replay.py" "$repo" "$out"
