#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_INNER/solve.time" -f "%e %M" timeout 2400 python -B reduce_inner.py 16 extended >"$JET_INNER/solve.json"
