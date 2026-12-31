#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_CURVE"
/usr/bin/time -o "$JET_CURVE/run.time" -f "%e %M" timeout 1800 nice -n 15 python -B curve.py 16 extended > "$JET_CURVE/result.json"
