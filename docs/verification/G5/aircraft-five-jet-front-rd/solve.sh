#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_FRONT/solve.time" -f "%e %M" timeout 2400 python -B frontal.py 16 extended >"$JET_FRONT/solve.log"
