#!/usr/bin/env bash
source environment.sh
pids=()
for row in "$@";do
    /usr/bin/time -o "$JET_FRONT/$row.time" -f "%e %M" timeout 2400 python -B combine.py 16 extended "$row" >"$JET_FRONT/$row.log" &
    pids+=("$!")
done
for job in "${pids[@]}";do wait "$job";done
