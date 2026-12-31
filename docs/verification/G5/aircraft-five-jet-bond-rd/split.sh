#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_BOND/split.time" -f '%e %M' timeout 2400 python -B split.py 16 extended > "$JET_BOND/split.json"
