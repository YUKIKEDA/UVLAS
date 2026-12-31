#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_RESIDUAL"
/usr/bin/time -o "$JET_RESIDUAL/solve.time" -f "%e %M" timeout 2400 python -B residual.py 16 extended run > "$JET_RESIDUAL/solve.log"
