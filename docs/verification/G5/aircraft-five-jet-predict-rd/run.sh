#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PREDICT"
/usr/bin/time -o "$JET_PREDICT/solve.time" -f "%e %M" timeout 1800 python -B stages.py 16 extended
