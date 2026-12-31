#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_BORDER"
pids=()
for row in "${@}";do
    /usr/bin/time -o "$JET_BORDER/$row.time" -f "%e %M" timeout 2400 python -B wing_blocks.py 16 extended "$row" >"$JET_BORDER/$row.log" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
