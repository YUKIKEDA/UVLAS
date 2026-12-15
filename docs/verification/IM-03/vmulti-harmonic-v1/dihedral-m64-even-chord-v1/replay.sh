#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
out=$2
mode=${3:-verify}
prefix="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
r0="$prefix/positive-core-observable-m32-v1"
r3="$prefix/dihedral-m16n64-continuous-v1"
r5="$prefix/dihedral-fine-axes-v1"
r6="$prefix/dihedral-signed-tail-v1"
r8="$prefix/dihedral-infinite-mixed-v1"
source "$r0/environment.sh" "$repo"
export PYTHONPATH="$here:$r8:$r6:$r5:$r3:$r0:$PYTHONPATH"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
python3 -B "$here/materialize_proof.py" "$r3/certify_dihedral.py" "$out/derived/half_proof.py"
if [[ "$mode" == run ]]; then
  exec 8>"$out/campaign.lock"
  flock -n 8
  if [[ ! -s "$out/ideal/archive.json" ]]; then
    python3 -B "$here/half_archive.py" "$repo" "$out/ideal"
  fi
  if [[ ! -s "$out/proof-ideal/summary.json" ]]; then
    python3 -B "$out/derived/half_proof.py" "$repo" "$out/ideal" "$out/proof-ideal"
  fi
elif [[ "$mode" != verify ]]; then
  printf '%s\n' 'Expected verify or run' >&2
  exit 2
fi
OPENBLAS_NUM_THREADS=2 python3 -B "$here/one_observation.py" "$repo" "$out" > "$out/result.json"
python3 -B "$here/endpoint_control.py" "$repo" > "$out/m64-endpoint-control.json"
python3 -B "$here/acceptance_gate.py" "$out/result.json" > "$out/conditional-budget.json"
if [[ $# -eq 4 ]]; then
  m32=$4
  OPENBLAS_NUM_THREADS=2 python3 -B "$here/even_solver.py" "$repo" "$m32/ideal" "$m32/proof-ideal/summary.json" > "$out/m32-probe.json"
  OPENBLAS_NUM_THREADS=2 python3 -B "$here/m32_tail_check.py" "$repo" "$m32" "$out/m32-probe.json" > "$out/m32-tail-probe.json"
  python3 -B "$here/preflight.py" "$repo" > "$out/m64-preflight.json"
fi
python3 -B - "$here" "$out" "$#" <<'PY'
import json
from pathlib import Path
import sys

here,out=map(Path,sys.argv[1:3])
def stable(x):
    if isinstance(x,dict):
        return {k:stable(v) for k,v in x.items() if not k.endswith("_seconds") and "rss" not in k}
    if isinstance(x,list):
        return [stable(y) for y in x]
    return x

def read(path):
    return stable(json.loads(path.read_bytes()))

files={"archive.json":"ideal/archive.json","operator.json":"proof-ideal/summary.json",
       "even-inverse.json":"even-inverse.json","result.json":"result.json",
       "m64-endpoint-control.json":"m64-endpoint-control.json",
       "conditional-budget.json":"conditional-budget.json"}
if int(sys.argv[3])==4:
    files.update((n,n) for n in ("m32-probe.json","m32-tail-probe.json","m64-preflight.json"))
for n,p in files.items():
    if read(here/n)!=read(out/p):
        raise SystemExit(f"Cannot reproduce the 5-degree even evidence at {n}")
print("Reproduced the full original action, even inverse, single signed observable and phase gate.")
PY
