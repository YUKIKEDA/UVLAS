#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
prefix=$(dirname "$here")
base="$prefix/dihedral-m128n256-recovery-v1"
legacy="$prefix/dihedral-m64-even-chord-v1/input-SHA256SUMS"
echo "fafb96bed054ae4e3e54ef722d97f5f71122263f1a63db87010931b5bb507946  $legacy" | sha256sum -c --quiet -
(cd "$repo" && sha256sum -c --quiet "$legacy")
source "$prefix/positive-core-observable-m32-v1/environment.sh" "$repo"
export PYTHONPATH="$prefix/dihedral-m16n64-continuous-v1:$prefix/positive-core-observable-m32-v1:$PYTHONPATH"
export PYTHONPATH="$prefix/dihedral-infinite-mixed-v1:$prefix/dihedral-signed-tail-v1:$prefix/dihedral-fine-axes-v1:$PYTHONPATH"
export PYTHONPATH="$prefix/dihedral-separated-budget-v1:$base:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
case "$#:${1:-}" in
    1:check)
        python3 -B "$here/check_axis.py"
        python3 -B "$here/check_grids.py"
        python3 -B "$here/probe.py" | cmp "$here/probe.json" -
        ;;
    1:compare)
        python3 -B "$here/compare_grids.py" "$here/saved" | cmp "$here/comparison.json" -
        python3 -B "$here/check_grids.py" "$here/saved" "$here/comparison.json"
        ;;
    2:matrix) python3 -B "$here/coefficients.py" "$2/matrix";;
    2:age) python3 -B "$here/age_axis.py" "$2";;
    2:solve) python3 -B "$here/solve_axis.py" "$2";;
    2:verify)
        for file in "$here"/saved/*/*.json; do
            dir=$(basename "$(dirname "$file")")
            cmp "$file" "$2/$dir/$(basename "$file")"
        done
        python3 -B "$here/audit_axis.py" "$2" | cmp "$here/audit.json" -
        python3 -B "$here/compare_grids.py" "$2" | cmp "$here/comparison.json" -
        ;;
    *) echo "usage: bash replay.sh check|compare|(matrix|age|solve|verify) RUN_DIR" >&2; exit 2;;
esac
