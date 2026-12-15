#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
snapshot=$2
out=$3
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
mkdir -p "$out"
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
export PYTHONPATH="$base/dihedral-axis-extension-v1:$base/continuous-age-phase-pilot-v1${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
toolroot=/home/raccoondog/mydata/programs/UVLAS/out/handoff-tools/ubuntu/root
(
  export PATH="$toolroot/usr/bin:$PATH"
  export LD_LIBRARY_PATH="$toolroot/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
  python3 -B -O "$run/build_product_probe.py" "$snapshot" "$out" > "$out/product-build.json"
) &
builder=$!
python3 -B -O "$run/grid_series.py" "$repo" "$out/series"
python3 -B -O "$run/analyse_series.py" "$out/series" > "$out/analysis.json"
cmp "$run/analysis.json" "$out/analysis.json"
python3 -B -O "$run/certified_core_sample.py" > "$out/core-sample.json"
python3 -B - "$run/core-sample.json" "$out/core-sample.json" <<'PY'
import json
from pathlib import Path
import sys

def stable(p):
    data=json.loads(Path(p).read_bytes())
    del data["elapsed_seconds"]
    return data

if stable(sys.argv[1])!=stable(sys.argv[2]):
    raise SystemExit("Core radius witness differs")
PY
wait "$builder"
export LD_LIBRARY_PATH="$toolroot/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
"$out/uvlas_test_coupling_case_wing_geometry" '[.vmulti-leading-square]' > "$out/product-run.log"
python3 -B - "$run/product-numeric.json" "$out/product-run.log" <<'PY'
import json
import sys
from pathlib import Path

target=json.loads(Path(sys.argv[1]).read_bytes())
observed=sorted((json.loads(l[len("V-MULTI "):])
                 for l in Path(sys.argv[2]).read_text().splitlines() if l.startswith("V-MULTI ")),
                key=lambda x:x["case"])
if observed!=target:
    raise SystemExit("Product test metrics differ")
PY
