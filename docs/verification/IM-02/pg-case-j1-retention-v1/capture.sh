#!/usr/bin/env bash
# One completed profile can be reused without running another nonlinear solve.
set -euo pipefail
if (( $# != 3 )); then
    echo "usage: bash capture.sh TEST_EXECUTABLE OUTPUT_DIR 1|2|3" >&2
    exit 2
fi
case "$3" in
    1) test_name=mixed-repeated-retirement;;
    2) test_name=mixed-sliding-retirement;;
    3) test_name=mixed-three-steps;;
    *) echo "Expected 1, 2 or 3" >&2; exit 2;;
esac
exe=$(realpath -e -- "$1")
root=$(cd -- "$2" && pwd -P)
here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
if [[ $root == "$repo" || $root == "$repo"/* || ! -x $exe ]]; then
    echo "Use an executable and a separate existing output directory" >&2
    exit 2
fi
digest=$(sha256sum "$exe" | cut -d' ' -f1)
expected="$root/binary.sha256"
if [[ ! -e "$expected" ]]; then
    tmp=$(mktemp "$root/binary.XXXXXXXX")
    sha256sum "$exe" > "$tmp"
    ln "$tmp" "$expected" || [[ -e "$expected" ]]
    unlink "$tmp"
fi
[[ $(cut -d' ' -f1 "$expected") == "$digest" ]]
dir="$root/$3"
if mkdir -- "$dir" 2>/dev/null; then
    cd -- "$(dirname -- "$exe")"
    "$exe" "[.$test_name]" --rng-seed 19 > "$dir/output" 2> "$dir/stderr"
    [[ $(sha256sum "$exe" | cut -d' ' -f1) == "$digest" ]]
    cd "$dir"
    sha256sum output > success.sha256
fi
cd "$dir"
[[ $(sha256sum output) == "$(cat success.sha256)" ]]
python3 -B - "$here" "$3" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, sys.argv[1])
import windows

windows.parse(int(sys.argv[2]), Path("output").read_text(encoding="utf-8"))
PY
target="$root/window-$3.txt"
if [[ ! -e $target ]]; then
    tmp=$(mktemp "$root/sample.XXXXXXXX")
    cp output "$tmp"
    ln "$tmp" "$target" || [[ -e "$target" ]]
    unlink "$tmp"
fi
cmp output "$target"
