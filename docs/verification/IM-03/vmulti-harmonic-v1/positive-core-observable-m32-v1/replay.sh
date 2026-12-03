#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
ideal=$2
out=$3
mode=${4:-verify}
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
source "$run/environment.sh" "$repo"
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$run" == "$(realpath "$out")" ]]; then
  printf '%s\n' "Keep the replay output separate from the evidence" >&2
  exit 2
fi
positive="$out/positive/q-positive-48.npy"
if [[ "$mode" == run ]]; then
  if [[ ! -s "$out/sample-assembly.json" ]]; then
    python3 -B -O "$run/assemble_positive.py" "$repo" "$out/positive" "$ideal" probe > "$out/sample-assembly.pending.json"
    mv "$out/sample-assembly.pending.json" "$out/sample-assembly.json"
  fi
  if [[ ! -s "$out/full-assembly.json" ]]; then
    python3 -B -O "$run/assemble_positive.py" "$repo" "$out/positive" "$ideal" full > "$out/full-assembly.pending.json"
    mv "$out/full-assembly.pending.json" "$out/full-assembly.json"
  fi
  python3 -B -O "$run/positive_certify.py" "$repo" "$positive" "$out/operator-positive-pilot" pilot
  python3 -B -O "$run/positive_certify.py" "$repo" "$positive" "$out/operator-positive-full" full
  for side in even odd; do
    if [[ ! -s "$out/inverse-$side.json" ]]; then
      OPENBLAS_NUM_THREADS=2 python3 -B -O "$run/positive_inverse.py" "$out" "$side" > "$out/inverse-$side.pending.json"
      mv "$out/inverse-$side.pending.json" "$out/inverse-$side.json"
    fi
  done
  python3 -B -O "$run/positive_observations.py" "$repo" "$ideal" "$out" > "$out/observations.pending.json"
  mv "$out/observations.pending.json" "$out/observations.json"
  python3 -B -O "$run/positive_shape.py" "$repo" "$out" > "$out/positive-shape.pending.json"
  mv "$out/positive-shape.pending.json" "$out/positive-shape.json"
elif [[ "$mode" != verify ]]; then
  printf '%s\n' "Expected mode verify or run" >&2
  exit 2
fi
python3 -B -O "$run/combine_positive.py" "$repo" "$out" > "$out/combined.pending.json"
mv "$out/combined.pending.json" "$out/combined.json"
cmp "$run/combined.json" "$out/combined.json"
python3 -B -O "$run/positive_certify.py" "$repo" "$positive" "$out/direct" direct > "$out/core-direct.json"
cmp "$run/core-direct.json" "$out/core-direct.json"
python3 -B -O "$run/dihedral_small.py" "$repo" > "$out/dihedral.json"
python3 -B - "$run" "$out" "$ideal" <<'PY'
from hashlib import file_digest
import json
from pathlib import Path
import sys

source,actual,ideal=map(Path,sys.argv[1:])

def stable(value):
    if isinstance(value,dict):
        return {k:stable(v) for k,v in value.items() if not k.endswith("_seconds") and "rss" not in k}
    if isinstance(value,list):
        return [stable(v) for v in value]
    return value

proof=json.loads((source/"observations.json").read_bytes())
for path,digest in ((ideal,proof["ideal_sha256"]),
                    (actual/"positive/q-positive-48.npy",proof["positive_sha256"])):
    with path.open("rb") as stream:
        if file_digest(stream,"sha256").hexdigest()!=digest:
            raise SystemExit(f"Archive identity differs at {path}")
for a,b in (("dihedral.json","dihedral.json"),("positive-shape.json","positive-shape.json"),
            ("full-assembly.json","full-assembly.json"),
            ("operator-full.json","operator-positive-full/summary.json"),
            ("operator-pilot.json","operator-positive-pilot/summary.json")):
    x,y=map(lambda p:stable(json.loads(p.read_bytes())),(source/a,actual/b))
    if x!=y:
        raise SystemExit(f"The scope or numeric evidence differs at {a}")
print("Reproduced positive continuous, archived observation and all sixteen 5-degree controls.")
PY
