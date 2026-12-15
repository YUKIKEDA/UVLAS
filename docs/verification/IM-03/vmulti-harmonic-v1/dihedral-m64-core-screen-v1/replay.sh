#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
ideal=$2
out=$3
prefix="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
r0="$prefix/positive-core-observable-m32-v1"
r3="$prefix/dihedral-m16n64-continuous-v1"
r9="$prefix/dihedral-m64-even-chord-v1"
source "$r0/environment.sh" "$repo"
export PYTHONPATH="$r9:$r3:$r0:$PYTHONPATH"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
python3 -B "$here/m64_core_screen.py" "$repo" "$ideal" > "$out/result.json"
python3 -B "$here/scoped_budget.py" "$repo" "$out/result.json" > "$out/conditional-comparison.json"
python3 -B - "$here" "$out" <<'PY'
import json
from pathlib import Path
import sys

left,right=map(Path,sys.argv[1:])
def stable(v):
    if isinstance(v,dict):
        return {k:stable(x) for k,x in v.items() if not k.endswith("_seconds") and "rss" not in k}
    if isinstance(v,list):
        return [stable(x) for x in v]
    return v
for f in ("result.json","conditional-comparison.json"):
    a,b=(stable(json.loads((p/f).read_bytes())) for p in (left,right))
    if a!=b:
        raise SystemExit(f"The 5-degree M64 core screen changed at {f}")
print("Replicated twenty original rows, both scaled and unscaled norm obstructions, and the comparison scope.")
PY
