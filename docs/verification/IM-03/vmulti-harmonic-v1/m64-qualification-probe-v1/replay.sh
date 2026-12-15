#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
archive=$2
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
out=$(mktemp -d)
trap 'rm -r "$out"' EXIT
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
export PYTHONPATH="$base/dynamic-all-mirror-continuous-v1:$base/static-all-mirror-roundoff-v1:$base/stored-inverse-defect-v1:$base/individual-age-roots-pilot-v1:$base/gauss48-eight-row-roundoff-v1:$base/continuous-age-phase-pilot-v1:$base/grid-axes-v1:$base/gauss48-batch-roundoff-v1:$base/gauss48-roundoff-bridge-v1:$base/grouped-age-remainder-pilot-v1:$base/closed-edge-reuse-pilot-v1:$base/near-far-original-rows-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B -O "$run/m64_conditions.py" "$repo" > "$out/conditions.json"
python3 -B -O "$run/inverse_probe.py" "$archive" > "$out/inverse.json"
python3 -B -O "$run/m64_operator_probe.py" "$repo" "$archive" > "$out/operator.json"
python3 -B -O "$run/m64_split_inverse.py" "$archive" probe > "$out/split.json"
python3 -B -O "$run/m64_operator_sweep.py" "$repo" "$archive" "$out/near" near
cp "$out/near/summary.json" "$out/near-summary.json"
python3 -B - "$run" "$out" <<'PY'
import json
from pathlib import Path
import sys

def stable(value):
    if isinstance(value, dict):
        return {k: stable(v) for k, v in value.items() if not k.endswith("_seconds") and "rss" not in k}
    if isinstance(value, list):
        return [stable(i) for i in value]
    return value

for name in ("conditions.json","inverse.json","operator.json","split.json","near-summary.json"):
    a,b=(json.loads((Path(d)/name).read_bytes()) for d in sys.argv[1:])
    if stable(a)!=stable(b):
        raise SystemExit(f"Changed numerical evidence: {name}")
print("Reproduced the M64 conditional budgets, restricted inverse and operator samples")
PY
