#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_GRAVITY/solve.time" -f "%e %M" timeout 2400 python -B linear_load.py 16 extended > "$JET_GRAVITY/result.json"
