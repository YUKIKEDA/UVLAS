#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_RESIDUAL"
/usr/bin/time -o "$JET_RESIDUAL/parts.time" -f "%e %M" timeout 2400 python -B separate.py 16 extended > "$JET_RESIDUAL/parts.log"
