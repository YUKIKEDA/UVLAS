#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
out=$(mktemp -d)
matrix=$1
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/closed-edge-reuse-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/check_replay.py" "$repo"
for stage in select preflight rows; do
    filename=$stage
    if [[ $stage == select ]]; then filename=selection; fi
    python3 -B -O "$run/observation_rows.py" "$stage" "$matrix" "$out/candidates.npz" \
        --approval "$out/preflight.json" > "$out/$filename.json"
done
python3 -B -O "$run/weight_coverage.py" "$out/candidates.npz" > "$out/coverage.json"
python3 -B -O "$run/weight_coverage.py" "$out/candidates.npz" --cost-from "$out/rows.json" > "$out/cost.json"
python3 -B -O "$run/check_replay.py" "$repo" "$out"
