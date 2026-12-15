#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
out=$2
mode=${3:-verify}
prefix="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
prior="$prefix/positive-core-observable-m32-v1"
v3="$prefix/dihedral-m16n64-continuous-v1"
v5="$prefix/dihedral-fine-axes-v1"
source "$prior/environment.sh" "$repo"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
python3 -B "$here/materialize_mixed.py" "$prefix" "$out/derived"
export PYTHONPATH="$out/derived:$v5:$v3:$prior:$PYTHONPATH"
if [[ "$mode" == run ]]; then
  exec 8>"$out/campaign.lock"
  flock -n 8
  if [[ ! -s "$out/ideal/archive.json" ]]; then
    python3 -B "$out/derived/mixed_archive.py" "$repo" "$out/ideal" 32 128
  fi
  if [[ ! -s "$out/proof-ideal/summary.json" ]]; then
    python3 -B "$out/derived/certify_dihedral.py" "$repo" "$out/ideal" "$out/proof-ideal"
  fi
elif [[ "$mode" != verify ]]; then
  printf '%s\n' 'Expected verify or run' >&2
  exit 2
fi
python3 -B "$v5/qualify_axis.py" "$repo" "$out" > "$out/observable.pending.json"
mv "$out/observable.pending.json" "$out/observable.json"
python3 -B "$here/compare_mixed.py" "$repo" "$out" > "$out/mixed.json"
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

for key,source in (("archive.json","ideal/archive.json"),("operator.json","proof-ideal/summary.json"),
                   ("dual.json","dual-ideal.json"),("observable.json","observable.json"),
                   ("mixed.json","mixed.json")):
    if read(here/key)!=read(out/source):
        raise SystemExit(f"Could not reproduce the 5-degree mixed-grid evidence at {key}")
print("Reproduced all 8192 original-row evidence, 16 observation disks and both mixed rectangles.")
PY
