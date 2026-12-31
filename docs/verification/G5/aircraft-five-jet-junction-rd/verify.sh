#!/usr/bin/env bash
source environment.sh
/usr/bin/time -o "$JET_JUNCTION/check.time" -f "%e %M" timeout 2400 python -B apply_border.py 16 extended >"$JET_JUNCTION/result.json"
python -B supports.py 16 extended > "$JET_JUNCTION/supports.json"
