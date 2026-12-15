#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
out=$2
mode=${3:-verify}
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
source "$run/environment.sh" "$repo"
mkdir -p "$out"
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
matrix="$out/original/gauss-48.npy"
if [[ "$mode" == run ]]; then
  if [[ ! -f "$out/capture-full.json" ]]; then
    python3 -B -O "$run/capture_m16.py" "$repo" "$out/original" full > "$out/capture-full.pending.json"
    mv "$out/capture-full.pending.json" "$out/capture-full.json"
  fi
  probe_args=()
  if [[ -e "$out/operator-probe/ticket.json" ]]; then probe_args=(--resume); fi
  python3 -B -O "$run/m16_proof.py" "$repo" "$matrix" "$out/operator-probe" probe "${probe_args[@]}"
  args=()
  if [[ -e "$out/operator-all/ticket.json" ]]; then args=(--resume); fi
  python3 -B -O "$run/m16_proof.py" "$repo" "$matrix" "$out/operator-all" full "${args[@]}"
  for task in even odd residual shape; do
    file="$out/$task.json"
    blas=1
    case "$task" in
      even|odd) file="$out/inverse-$task.json"; blas=2;;
    esac
    if [[ ! -s "$file" ]]; then
      OPENBLAS_NUM_THREADS="$blas" python3 -B -O "$run/m16_proof.py" "$repo" "$matrix" "$out/aux" "$task" > "$file.pending"
      mv "$file.pending" "$file"
    fi
  done
elif [[ "$mode" != verify ]]; then
  printf '%s\n' "Expected mode verify or run" >&2
  exit 2
fi
python3 -B -O "$run/combine_m16.py" "$repo" "$out" > "$out/combined.pending.json"
mv "$out/combined.pending.json" "$out/combined.json"
cmp "$run/combined.json" "$out/combined.json"
python3 -B - "$run" "$out" <<'PY'
import json
from hashlib import file_digest
from pathlib import Path
import sys

record,out=map(Path,sys.argv[1:])
source=json.loads((record/"capture-full.json").read_bytes())
reproduced=json.loads((out/"capture-full.json").read_bytes())
for key in ("rows","load_complex_count","all_archived_load_bits_equal",
            "frozen_rhs_and_rule_checks_equal","old_report_sha256","matrix_sha256","matrix_bytes"):
    if source[key]!=reproduced[key]:
        raise SystemExit("Changed M16 capture identity")
with (out/"original/gauss-48.npy").open("rb") as archive:
    if file_digest(archive,"sha256").hexdigest()!=source["matrix_sha256"]:
        raise SystemExit("M16 source matrix hash mismatch")
for path,receipt in (("shape.json","shape.json"),("operator-summary.json","operator-all/summary.json"),
                     ("operator-probe-summary.json","operator-probe/summary.json")):
    former,latter=[json.loads(p.read_bytes()) for p in (record/path,out/receipt)]
    for data in (former,latter):
        data.pop("elapsed_seconds",None)
    if former!=latter:
        raise SystemExit(f"Changed M16 canonical numeric output: {path}")
print("Reproduced the frozen M16 gates, full phase evidence and the three-grid comparison")
PY
