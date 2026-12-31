#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_DUAL"
/usr/bin/time -o "$JET_DUAL/run.time" -f "%e %M" timeout 1200 python -B dual.py 16 extended > "$JET_DUAL/check.jsonl"
