#!/usr/bin/env bash
# Python 3.12, NumPy 2.3.5, SciPy 1.16.3, python-flint 0.8.0.
# check MATRIX uses only the first 512 committed representative rows.
# run MATRIX PROOF OUTPUT --panels 512 --slabs 256 requires both final seals.
# Repeating run validates committed files and resumes unfinished stages.
# This produces numerical columns; it does not certify the all-entry defect.
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
mode=${1:?choose check or run}
shift
prefix=$(dirname "$here")
legacy="$prefix/dihedral-m64-even-chord-v1/input-SHA256SUMS"
echo "fafb96bed054ae4e3e54ef722d97f5f71122263f1a63db87010931b5bb507946  $legacy" | sha256sum -c --quiet -
(cd "$repo" && sha256sum -c --quiet "$legacy")
source "$prefix/positive-core-observable-m32-v1/environment.sh" "$repo"
export PYTHONPATH="$prefix/dihedral-m16n64-continuous-v1:$prefix/positive-core-observable-m32-v1:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
case "$mode" in
    check) exec python3 -B "$here/check_lu.py" "$repo" "$@" ;;
    run) exec python3 -B "$here/formal_lu.py" "$repo" "$@" ;;
    *) echo "Expected check or run" >&2; exit 2 ;;
esac
