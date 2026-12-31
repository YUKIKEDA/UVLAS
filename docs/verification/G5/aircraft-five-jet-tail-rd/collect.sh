#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_TAIL/whole.time" -f '%e %M' timeout 2400 python -B aircraft.py 16 extended > "$JET_TAIL/whole.json"
