#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
out=$(mktemp -d)
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/check_replay.py" "$repo"
python3 -B -O "$run/group_age_bound.py" "$repo" > "$out/pilot.json"
python3 -B -O "$run/apply_group_budget.py" "$repo" "$out/pilot.json" > "$out/grouped-contractions.json"
python3 -B -O "$run/geometry_probe.py" "$repo" > "$out/n128-geometry.json"
python3 -B -O "$run/refine_failed_groups.py" "$repo" > "$out/n128-refinement.json"
python3 -B -O "$run/check_replay.py" "$repo" "$out"
