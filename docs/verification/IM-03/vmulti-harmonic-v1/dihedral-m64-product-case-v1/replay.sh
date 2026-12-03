#!/usr/bin/env bash
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
out=$2
( cd "$repo" && sha256sum -c "$here/input-SHA256SUMS" )
( cd "$here" && sha256sum -c SHA256SUMS )
mkdir -p "$out"
if [[ $(realpath "$out") == "$here" || $(realpath "$out") == "$repo" ]]; then
  printf '%s\n' 'Supply a separate output directory' >&2
  exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 -B "$here/prepare_case.py" "$repo" "$out/formal"
python3 -B "$here/compare_geometry.py" "$repo" "$out/formal/d5-m64-n128-mirror.json" \
  > "$out/formal/coordinate-differences.json"
python3 -B "$here/allocation.py" > "$out/allocation.json"
cmp "$here/construction.json" "$out/formal/construction.json"
cmp "$here/coordinate-differences.json" "$out/formal/coordinate-differences.json"
cmp "$here/allocation.json" "$out/allocation.json"

if [[ $# -eq 3 ]]; then
  build=$(realpath "$3")
  python3 -B "$here/build_probe.py" "$build" "$out"
  python3 -B "$here/prepare_case.py" "$repo" "$out/small" --m 2 --n 8
  UVLAS_FORMAL_MIRRORED_CASE="$out/small/d5-m2-n8-mirror.json" UVLAS_FORMAL_MIRRORED_CHORD=2 \
    "$out/product_preflight" '[.formal-mirrored-admission]' > "$out/preflight-small.log"
  UVLAS_FORMAL_MIRRORED_CASE="$out/formal/d5-m64-n128-mirror.json" UVLAS_FORMAL_MIRRORED_CHORD=64 \
    /usr/bin/time -v -o "$out/preflight-time.log" timeout -k 5 180 \
    "$out/product_preflight" '[.formal-mirrored-admission]' > "$out/preflight-formal.log"
fi
