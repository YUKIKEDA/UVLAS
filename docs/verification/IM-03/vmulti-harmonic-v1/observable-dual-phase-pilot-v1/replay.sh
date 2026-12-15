#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$run" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
m64="$base/horizontal-m64-chord-extension-v1"
out=$(mktemp -d)
python3 -B -O "$run/check_replay.py" check "$repo"
python3 -B -O "$m64/evidence.py" prepare "$repo" "$out/drivers"
export PYTHONPATH="$out/drivers:$base/continuous-age-phase-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/dual_phase.py" "$repo" small > "$out/small.json"
if [[ $# == 0 ]]; then
    python3 -B -O "$run/check_replay.py" compare "$repo" "$out" small.json
elif [[ $# == 2 ]]; then
    python3 -B -O "$run/check_replay.py" matrices "$repo" "$1" "$2"
    python3 -B -O "$run/dual_phase.py" "$repo" large --matrix "$1" \
        --archive "$base/horizontal-joint-extension-v1/d0-m32-n128.json" > "$out/m32.json"
    python3 -B -O "$run/dual_phase.py" "$repo" large --matrix "$2" \
        --archive "$m64/d0-m64-n128.json" > "$out/m64.json"
    python3 -B -O "$run/dominance_probe.py" "$1" "$2" > "$out/dominance.json"
    python3 -B -O "$run/check_replay.py" compare "$repo" "$out" small.json m32.json m64.json dominance.json
else
    printf '%s\n' 'Expected no arguments or both original matrix paths in M32, M64 order' >&2
    exit 2
fi
