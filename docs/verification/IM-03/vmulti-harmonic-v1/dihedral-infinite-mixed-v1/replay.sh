#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
joint64=$2
axis=$3
joint128=$4
out=$5
prior="$here/../positive-core-observable-m32-v1"
v3="$here/../dihedral-m16n64-continuous-v1"
v5="$here/../dihedral-fine-axes-v1"
v6="$here/../dihedral-signed-tail-v1"
v7="$here/../dihedral-m32n128-mixed-v1"
source "$prior/environment.sh" "$repo"
export PYTHONPATH="$v7:$v6:$v5:$v3:$prior:$PYTHONPATH"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
for grid in '8 32' '8 64' '16 32' '16 64' '16 128' '32 64' '32 128'; do
  read -r m n <<< "$grid"
  label="m${m}n$n"
  storage="$axis/$label"
  if [[ "$label" == m16n64 ]]; then storage="$joint64"; fi
  if [[ "$label" == m32n128 ]]; then storage="$joint128"; fi
  python3 -B "$here/high_endpoint.py" "$repo" "$storage" "$m" "$n" > "$out/high-$label.json"
done
python3 -B "$here/higher_control.py" "$repo" > "$out/controls.json"
python3 -B "$here/infinite_mixed.py" "$out" > "$out/result.json"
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

for name in ("high-m8n32.json","high-m8n64.json","high-m16n32.json","high-m16n64.json",
             "high-m16n128.json","high-m32n64.json","high-m32n128.json","controls.json","result.json"):
    if read(here/name)!=read(out/name):
        raise SystemExit(f"Could not reproduce signed semi-infinite evidence at {name}")
print("Reproduced all seven signed endpoints, twelve closed-ring controls and both mixed rectangles.")
PY
