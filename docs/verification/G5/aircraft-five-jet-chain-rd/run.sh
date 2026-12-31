#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_CHAIN"
/usr/bin/time -o "$JET_CHAIN/run.time" -f "%e %M" timeout 43200 python -B follow.py 16 extended
