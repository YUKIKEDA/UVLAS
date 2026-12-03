#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
out=$(mktemp -d)
matrix=$1
export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/closed-edge-reuse-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
case "${2-probe}" in
probe) size=1024; expected=probe-96.json ;;
full) size=4096; expected=full.json ;;
*) printf '%s\n' 'Usage: replay.sh MATRIX [probe|full]' >&2; exit 2 ;;
esac
python3 -B -O "$run/check_replay.py" verify "$repo"
python3 -B -O "$run/verified_inverse_bound.py" "$repo" "$matrix" --size "$size" > "$out/$expected" 2> "$out/evidence.log"
python3 -B -O "$run/check_replay.py" compare "$run/$expected" "$out/$expected"
if [[ $size == 4096 ]]; then
    python3 -B -O "$base/observable-continuous-rows-v1/observation_rows.py" select "$matrix" \
        "$out/candidates.npz" > "$out/selection.json"
    python3 -B -O "$run/operator_budget.py" "$repo" "$out/$expected" "$out/candidates.npz" > "$out/operator-budget.json"
    cmp "$run/operator-budget.json" "$out/operator-budget.json"
fi
