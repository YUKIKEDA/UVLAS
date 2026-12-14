#!/usr/bin/env bash
# probe: replay the original 27146 and mirrored 27381 with both fallback paths.
# run MATRIX PROOF --groups 8 --workers 2: add up to eight committed groups.
# run MATRIX PROOF --groups 0: check the archived prefix without computing rows.
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
mode=${1:?choose probe, check or run}
shift
prefix=$(dirname "$here")
legacy="$prefix/dihedral-m64-even-chord-v1/input-SHA256SUMS"
echo "fafb96bed054ae4e3e54ef722d97f5f71122263f1a63db87010931b5bb507946  $legacy" | sha256sum -c --quiet -
(cd "$repo" && sha256sum -c --quiet "$legacy")
source "$prefix/positive-core-observable-m32-v1/environment.sh" "$repo"
export PYTHONPATH="$prefix/dihedral-m16n64-continuous-v1:$prefix/positive-core-observable-m32-v1:$PYTHONPATH"
case "$mode" in
    check) exec python3 -B "$here/check_age.py" ;;
    probe) exec python3 -B "$here/age_proof.py" "$repo" ;;
    run) exec python3 -B "$here/age_blocks.py" "$repo" "$@" ;;
    *) echo "Expected probe, check or run" >&2; exit 2 ;;
esac
