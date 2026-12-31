#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_ADAPT"
/usr/bin/time -o "$JET_ADAPT/run.time" -f "%e %M" timeout 43200 nice -n 15 python -B adaptive.py 16 extended
