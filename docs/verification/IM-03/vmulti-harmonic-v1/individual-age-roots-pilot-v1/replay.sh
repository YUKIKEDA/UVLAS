#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
output=$(mktemp -d)
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/grouped-age-remainder-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/check_replay.py" verify "$repo"
python3 -B -O "$run/individual_root_probe.py" "$repo" > "$output/probe.json"
python3 -B -O "$run/check_replay.py" compare "$run/detailed.json" "$output/probe.json"
