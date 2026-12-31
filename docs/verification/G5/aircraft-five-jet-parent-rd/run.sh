#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PARENT"
timeout 120 python -B scales.py 16 extended > "$JET_PARENT/scale.json"
/usr/bin/time -o "$JET_PARENT/solve.time" -f "%e %M" timeout 1600 python -B parent_step.py 16 extended
