#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_DIRECT"
/usr/bin/time -o "$JET_DIRECT/run.time" -f "%e %M" timeout 2400 python -B diagnose.py 16 extended
