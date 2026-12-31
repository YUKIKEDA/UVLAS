#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_CUBIC"
/usr/bin/time -o "$JET_CUBIC/check.time" -f "%e %M" timeout 1800 python -B check_path.py 16 extended 0 > "$JET_CUBIC/check.jsonl"
