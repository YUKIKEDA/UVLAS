#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
archive=$2
out=$3
mode=${4:-verify}
src="$repo/docs/verification/IM-03/vmulti-harmonic-v1/m64-qualification-probe-v1"
source "$src/environment.sh" "$repo"
export PYTHONPATH="$src:${PYTHONPATH}"
(cd "$run" && sha256sum -c SHA256SUMS)
mkdir -p "$out/inverse-all"
if [[ "$mode" == run ]]; then
  flags=()
  if [[ -e "$out/operator-all/ticket.json" ]]; then flags=(--resume); fi
  python3 -B -O "$src/m64_operator_sweep.py" "$repo" "$archive" "$out/operator-all" full "${flags[@]}"
  for side in even odd; do
    if [[ ! -s "$out/inverse-all/$side.json" ]]; then
      OPENBLAS_NUM_THREADS=2 python3 -B -O "$src/m64_split_inverse.py" "$archive" "$side" > "$out/inverse-all/$side.pending.json"
      mv "$out/inverse-all/$side.pending.json" "$out/inverse-all/$side.json"
    fi
  done
elif [[ "$mode" != verify ]]; then
  printf '%s\n' "Expected mode verify or run" >&2
  exit 2
fi
python3 -B -O "$run/check_m64_full.py" "$repo" "$out/operator-all" "$out/inverse-all" > "$out/full-combined.pending.json"
mv "$out/full-combined.pending.json" "$out/full-combined.json"
cmp "$run/full-combined.json" "$out/full-combined.json"
python3 -B -O "$run/m64_worst_controls.py" "$repo" "$archive" "$out/operator-all" > "$out/full-controls.pending.json"
mv "$out/full-controls.pending.json" "$out/full-controls.json"
cmp "$run/full-controls.json" "$out/full-controls.json"
if [[ "$mode" == run || ! -s "$out/shape.json" ]]; then
  python3 -B -O "$run/m64_frozen_layout.py" "$repo" "$archive" > "$out/shape.pending.json"
  mv "$out/shape.pending.json" "$out/shape.json"
fi
python3 -B - "$run" "$out" <<'PY'
import json
from pathlib import Path
import sys

def stable(path):
    value = json.loads(path.read_bytes())
    del value["elapsed_seconds"]
    return value

reference,replay=(Path(path)/"shape.json" for path in sys.argv[1:])
if stable(reference)!=stable(replay):
    raise SystemExit("Changed M64 frozen release bit audit")
PY
