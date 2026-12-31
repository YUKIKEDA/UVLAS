#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_DOT"
/usr/bin/time -o "$JET_DOT/run.time" -f "%e %M" timeout 1200 python -B dot.py 16 extended > "$JET_DOT/result.json"
