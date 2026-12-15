#!/usr/bin/env bash
# Without arguments, compare the preserved receipts with the archived finite product.
# With a campaign directory, also verify the row archive and exact-integer dot controls.
set -euo pipefail
if (( $# > 1 )); then
    echo "usage: bash verify_formal.sh [campaign]" >&2
    exit 2
fi
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
prefix=$(dirname "$here")
saved="$here/formal"
(cd "$saved" && sha256sum --check --strict --quiet SHA256SUMS)
source "$prefix/positive-core-observable-m32-v1/environment.sh" "$repo"
export PYTHONPATH="$prefix/dihedral-m16n64-continuous-v1:$prefix/positive-core-observable-m32-v1:$PYTHONPATH"
export PYTHONPATH="$prefix/dihedral-infinite-mixed-v1:$prefix/dihedral-signed-tail-v1:$prefix/dihedral-fine-axes-v1:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
if (( $# == 1 )); then
    run=$(cd -- "$1" && pwd)
    for file in "$saved"/*/*.json; do
        cmp "$file" "$run/${file#"$saved"/}"
    done
    python3 -B "$here/audit_formal.py" "$repo" "$run" | cmp "$saved/audit-formal.json" -
    echo "Verified the row archive and integer dot controls"
fi
python3 -B "$here/compare_direct.py" "$saved" | cmp "$saved/direct-result.json" -
echo "Reproduced all 16 finite comparisons"
