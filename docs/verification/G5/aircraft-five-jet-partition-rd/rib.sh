#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PART"
for job in "$@"; do
    n=${job%-*}
    first=${job#*-}
    /usr/bin/time -f '%e %M' -o "$JET_PART/$job.time" timeout 2400 python -B pieces.py "$n" extended "$first" 4 44 > "$JET_PART/$job.log"
done
