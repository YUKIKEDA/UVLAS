#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
archive=$2
static_full=$3
scratch=$4
mode=${5:-pilot}
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
mkdir -p "$scratch"
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
if [[ ! -s "$scratch/pilot64/summary.json" ]]; then
  bash "$run/run.sh" "$repo" "$archive" --batch "$scratch/pilot64" --mode pilot --processes 4
fi
cmp "$run/pilot64-summary.json" "$scratch/pilot64/summary.json"
python3 -B -O "$run/verify_dynamic_sweep.py" "$scratch/pilot64" "$static_full" pilot > "$scratch/pilot-independent.json"
cmp "$run/pilot64-independent.json" "$scratch/pilot-independent.json"
if [[ "$mode" == full ]]; then
  full_dir="$scratch/full-adaptive"
  flags=()
  if [[ -f "$full_dir/ticket.json" ]]; then flags=(--resume); fi
  bash "$run/run.sh" "$repo" "$archive" --batch "$full_dir" --mode full --processes 4 "${flags[@]}"
  cmp "$run/full-summary.json" "$full_dir/summary.json"
  python3 -B -O "$run/verify_dynamic_sweep.py" "$full_dir" "$static_full" full > "$scratch/independent.json"
  cmp "$run/independent.json" "$scratch/independent.json"
  python3 -B -O "$run/fold_observable.py" "$repo" "$scratch/independent.json" > "$scratch/observable.json"
  cmp "$run/observable.json" "$scratch/observable.json"
  export PYTHONPATH="$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-roundoff-bridge-v1:$base/grouped-age-remainder-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  python3 -B -O "$run/audit_dynamic_controls.py" "$repo" "$archive" "$full_dir" "$scratch/independent.json" > "$scratch/controls.json"
  cmp "$run/controls.json" "$scratch/controls.json"
elif [[ "$mode" != pilot ]]; then
  printf '%s\n' "Expected mode pilot or full" >&2
  exit 2
fi
