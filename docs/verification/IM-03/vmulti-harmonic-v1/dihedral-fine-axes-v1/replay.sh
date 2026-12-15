#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
out=$2
mode=${3:-verify}
previous="$here/../dihedral-m16n64-continuous-v1"
prior="$here/../positive-core-observable-m32-v1"
source "$prior/environment.sh" "$repo"
(cd "$here" && sha256sum -c SHA256SUMS)
(cd "$repo" && sha256sum -c "$here/input-SHA256SUMS")
mkdir -p "$out"
if [[ "$(realpath "$out")" == "$here" ]]; then
  printf '%s\n' 'Replay requires a separate output directory' >&2
  exit 2
fi
python3 -B "$here/materialize.py" "$previous/certify_dihedral.py" "$out/derived/certify_dihedral.py"
export PYTHONPATH="$out/derived:$previous:$prior:$PYTHONPATH"
for grid in '32 64' '16 128' '8 64' '16 32' '8 32'; do
  read -r m n <<< "$grid"
  label="m${m}n$n"
  target="$out/$label"
  work="$out/derived"
  if [[ "$label" == m8n32 ]]; then
    work="$out/derived-mix"
    python3 -B "$here/materialize.py" "$previous/certify_dihedral.py" "$work/certify_dihedral.py" first-mixed-anchor
  fi
  if [[ "$mode" == run ]]; then
    if [[ ! -s "$target/ideal/archive.json" ]]; then
      python3 -B "$here/archive_axis.py" "$repo" "$target/ideal" "$m" "$n"
    fi
    if [[ ! -s "$target/proof-ideal/summary.json" ]]; then
      PYTHONPATH="$work:$PYTHONPATH" python3 -B "$work/certify_dihedral.py" "$repo" "$target/ideal" "$target/proof-ideal"
    fi
  elif [[ "$mode" != verify ]]; then
    printf '%s\n' 'Expected verify or run' >&2
    exit 2
  fi
  PYTHONPATH="$work:$PYTHONPATH" python3 -B "$here/qualify_axis.py" "$repo" "$target" > "$target/observable.pending.json"
  mv "$target/observable.pending.json" "$target/observable.json"
  cmp "$here/observable-$label.json" "$target/observable.json"
done
python3 -B "$here/compare_axes.py" "$repo" "$out" > "$out/result.json"
cmp "$here/result.json" "$out/result.json"
python3 -B "$here/summary.py" "$out/result.json" > "$out/summary.json"
cmp "$here/summary.json" "$out/summary.json"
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

for name in ("m32n64","m16n128","m8n64","m16n32","m8n32"):
    for description,local in (("archive","ideal/archive.json"),("operator","proof-ideal/summary.json"),
                              ("dual","dual-ideal.json")):
        if read(here/f"{description}-{name}.json")!=read(out/name/local):
            raise SystemExit(f"Could not reproduce {description} for {name}")
print("Reproduced both fine axes and three coarse original-row proofs, finite and semi-infinite comparisons, and bounds.")
PY
