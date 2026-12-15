#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
ref="$repo/docs/verification/IM-03/vmulti-harmonic-v1/continuous-age-phase-pilot-v1"
out=$(mktemp -d)
export PYTHONPATH="$ref${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/check_replay.py" "$repo"
python3 -B -O "$run/closed_edge_reuse.py" pilot > "$out/pilot.json"
python3 -B -O "$run/closed_edge_reuse.py" probe > "$out/probe.json"
python3 -B -O "$run/closed_edge_reuse.py" counts > "$out/counts.json"
python3 -B -O "$run/check_replay.py" "$repo" "$out"
