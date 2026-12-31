#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_MOMENT"
/usr/bin/time -o "$JET_MOMENT/result.time" -f '%e %M' timeout 2400 python -B lines.py 16 extended > "$JET_MOMENT/result.json"
