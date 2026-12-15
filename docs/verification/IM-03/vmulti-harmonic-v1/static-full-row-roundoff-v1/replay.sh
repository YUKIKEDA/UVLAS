#!/usr/bin/env bash
set -euo pipefail
run=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(git -C "$1" rev-parse --show-toplevel)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
res=$(mktemp)
trap 'rm -f "$res"' EXIT
(cd "$run" && sha256sum -c SHA256SUMS)
(cd "$base" && sha256sum -c "$run/input-SHA256SUMS")
bash "$run/run.sh" "$repo" "$2" > "$res"
python3 -B - "$run/full-row.json" "$res" <<'PY'
import json
import sys


def without_timing(value):
    if isinstance(value, dict):
        return {key: without_timing(item) for key, item in value.items()
                if key != "seconds" and not key.endswith("_seconds")}
    if isinstance(value, list):
        return [without_timing(item) for item in value]
    return value


with open(sys.argv[1]) as stored, open(sys.argv[2]) as reproduced:
    if without_timing(json.load(stored)) != without_timing(json.load(reproduced)):
        raise SystemExit("Changed static row evidence")
print("Reproduced the entire static row and both group comparisons")
PY
