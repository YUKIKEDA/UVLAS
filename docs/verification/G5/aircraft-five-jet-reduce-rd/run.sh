#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_REDUCE"
/usr/bin/time -o "$JET_REDUCE/run.time" -f "%e %M" timeout 1800 python -B reduce_step.py 16 extended
