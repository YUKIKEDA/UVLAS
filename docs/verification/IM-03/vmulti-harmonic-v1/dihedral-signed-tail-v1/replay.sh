#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
signed_base=$2
signed_fine=$3
out=$4
prior="$here/../positive-core-observable-m32-v1"
v3="$here/../dihedral-m16n64-continuous-v1"
v5="$here/../dihedral-fine-axes-v1"
source "$prior/environment.sh" "$repo"
export PYTHONPATH="$v5:$v3:$prior:$PYTHONPATH"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
python3 -B "$here/signed_tail.py" "$repo" "$signed_base" 64 > "$out/m16n64.json"
python3 -B "$here/signed_tail.py" "$repo" "$signed_fine" 128 > "$out/m16n128.json"
python3 -B "$here/compare_signed.py" "$out" > "$out/compare.json"
python3 -B "$here/check_endpoint.py" "$repo" > "$out/control.json"
python3 -B "$here/mixed_preflight.py" "$repo" > "$out/mixed-preflight.json"
python3 -B - "$here" "$out" <<'PY'
import json
from pathlib import Path
import sys

here,out=map(Path,sys.argv[1:])
def stable(x):
    if isinstance(x,dict):
        return {k:stable(v) for k,v in x.items() if not k.endswith("_seconds") and "rss" not in k}
    if isinstance(x,list):
        return [stable(y) for y in x]
    return x

def read(path):
    return stable(json.loads(path.read_bytes()))

for file in ("m16n64.json","m16n128.json","compare.json","control.json","mixed-preflight.json"):
    if read(here/file)!=read(out/file):
        raise SystemExit(f"Cannot reproduce 5-degree signed endpoint evidence at {file}")
print("Reproduced both signed endpoint bounds, twenty independent closures and the 8192-row preflight.")
PY
