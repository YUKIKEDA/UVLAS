#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
out=$2
mode=${3:-verify}
prior="$here/../positive-core-observable-m32-v1"
source "$prior/environment.sh" "$repo"
export PYTHONPATH="$prior:$PYTHONPATH"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
if [[ "$mode" == run ]]; then
  if [[ ! -s "$out/ideal/archive.json" || ! -s "$out/positive/archive.json" ]]; then
    python3 -B "$here/archive.py" "$repo" "$out"
  fi
  for core in ideal positive; do
    if [[ ! -s "$out/proof-$core/summary.json" ]]; then
      python3 -B "$here/certify_dihedral.py" "$repo" "$out/$core" "$out/proof-$core"
    fi
  done
elif [[ "$mode" != verify ]]; then
  printf '%s\n' 'Expected verify or run' >&2
  exit 2
fi
python3 -B "$here/dual_dihedral.py" "$repo" "$out" combine > "$out/result.json"
python3 -B "$here/tail_dihedral.py" "$repo" "$out" > "$out/tail.json"
python3 -B "$here/tail_control.py" "$repo" > "$out/tail-control.json"
python3 -B - "$here" "$out" <<'PY'
from pathlib import Path
from hashlib import file_digest
import json,sys

here,out=map(Path,sys.argv[1:])
def stable(x):
    if isinstance(x,list):
        return [stable(y) for y in x]
    if isinstance(x,dict):
        return {k:stable(v) for k,v in x.items() if not k.endswith("_seconds") and "rss" not in k}
    return x

def read(path):
    return json.loads(path.read_bytes())

comparisons={name:name for name in ("result.json","tail.json","tail-control.json",
                                    "dual-ideal.json","dual-positive.json")}
for side in ("ideal","positive"):
    comparisons[f"operator-{side}.json"]=f"proof-{side}/summary.json"
    comparisons[f"archive-{side}.json"]=f"{side}/archive.json"
    metadata=read(out/side/"archive.json")
    with (out/side/"q-positive-48.npy").open("rb") as f:
        if file_digest(f,"sha256").hexdigest()!=metadata["raw_sha256"]:
            raise SystemExit(f"Saved {side} 5-degree Gauss48 archive was changed")
for recorded,new in comparisons.items():
    if stable(read(here/recorded))!=stable(read(out/new)):
        raise SystemExit(f"The 5-degree evidence differs at {recorded}")
print("Both 2048-row kernel certificates, all 16 observations, and the finite tail controls reproduce.")
PY
