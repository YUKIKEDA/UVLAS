#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
prefix=$(dirname "$here")
legacy="$prefix/dihedral-m64-even-chord-v1/input-SHA256SUMS"
echo "fafb96bed054ae4e3e54ef722d97f5f71122263f1a63db87010931b5bb507946  $legacy" | sha256sum -c --quiet -
(cd "$repo" && sha256sum -c --quiet "$legacy")
source "$prefix/positive-core-observable-m32-v1/environment.sh" "$repo"
export PYTHONPATH="$prefix/dihedral-m16n64-continuous-v1:$prefix/positive-core-observable-m32-v1:$PYTHONPATH"
export PYTHONPATH="$prefix/dihedral-infinite-mixed-v1:$prefix/dihedral-signed-tail-v1:$prefix/dihedral-fine-axes-v1:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
exec python3 -B "$here/check_handoff.py" "$repo"
