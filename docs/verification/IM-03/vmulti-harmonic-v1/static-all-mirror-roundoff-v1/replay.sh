#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
archive=$2
scratch=$3
mode=${4:-pilot}
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
mkdir -p "$scratch"
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
for n in 1 2 3 4; do
  if [[ ! -f "$scratch/pilot-$n/summary.json" ]]; then
    bash "$run/run.sh" "$repo" "$archive" "$scratch/pilot-$n" --mode pilot --processes "$n"
  fi
  cmp "$run/pilot-summary.json" "$scratch/pilot-$n/summary.json"
  cmp "$scratch/pilot-1/numeric.json" "$scratch/pilot-$n/numeric.json"
done
python3 -B - "$run/pilot-summary.json" "$scratch/pilot-1/numeric.json" <<'PY'
from hashlib import sha256
import json
from pathlib import Path
import sys

expected = json.loads(Path(sys.argv[1]).read_bytes())["rows_sha256"]
if sha256(Path(sys.argv[2]).read_bytes()).hexdigest() != expected:
    raise SystemExit("Pilot data differ from the recorded digest")
PY
if [[ "$mode" == full ]]; then
  full_dir="$scratch/full"
  flag=()
  if [[ -f "$full_dir/ticket.json" ]]; then flag=(--resume); fi
  bash "$run/run.sh" "$repo" "$archive" "$full_dir" --mode full --processes 4 "${flag[@]}"
  cmp "$run/full-summary.json" "$full_dir/summary.json"
  python3 -B -O "$run/check_finished.py" "$full_dir" "$scratch/pilot-1" "$archive" > "$scratch/independent.json"
  cmp "$run/independent.json" "$scratch/independent.json"
  bash "$run/run.sh" "$repo" "$archive" --check-shape > "$scratch/frozen-shape.json"
  python3 -B - "$run/frozen-shape.json" "$scratch/frozen-shape.json" <<'PY'
import json
from pathlib import Path
import sys

def stable(path):
    data = json.loads(Path(path).read_bytes())
    del data["elapsed_seconds"]
    return data

if stable(sys.argv[1]) != stable(sys.argv[2]):
    raise SystemExit("Frozen static batch layout evidence changed")
PY
elif [[ "$mode" != pilot ]]; then
  printf '%s\n' "Expected mode pilot or full" >&2
  exit 2
fi
