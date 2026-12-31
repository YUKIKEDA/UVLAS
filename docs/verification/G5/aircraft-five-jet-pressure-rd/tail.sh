#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PRESSURE"
/usr/bin/time -o "$JET_PRESSURE/tail.time" -f "%e %M" timeout 2400 python -B pressure_tail.py 16 extended
