#!/usr/bin/env bash
# Run from an isolated checkout with Python 3.12, NumPy 2.3.5 and one BLAS thread.
# The legacy boundary check also uses python-flint 0.8.0 and SciPy 1.16.3.
# ./replay.sh probe
# ./replay.sh run --out /path/to/new/matrix  # one 64-row block per call
# ./replay.sh check-prefix /path/to/new/matrix  # after two runs, before completion
# ./replay.sh run --out /path/to/new/matrix --blocks 512  # resume to completion
# ./replay.sh verify --out /path/to/new/matrix
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=${1:?choose probe, run, check-prefix or verify}
shift
if [[ $mode == check-prefix ]]; then
    cd "$repo"
    legacy="$(dirname "$here")/dihedral-m64-even-chord-v1/input-SHA256SUMS"
    echo "fafb96bed054ae4e3e54ef722d97f5f71122263f1a63db87010931b5bb507946  $legacy" | sha256sum -c --quiet -
    sha256sum -c --quiet "$legacy"
    source "$(dirname "$here")/positive-core-observable-m32-v1/environment.sh" "$repo"
    export PYTHONPATH="$base/positive-core-observable-m32-v1:$PYTHONPATH"
    exec python3 -B "$here/check_pilot.py" "$repo" "$@"
fi
exec python3 -B "$here/recover.py" "$repo" "$mode" "$@"
