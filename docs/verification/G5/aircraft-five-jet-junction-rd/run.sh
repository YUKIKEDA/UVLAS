#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_JUNCTION"
pids=()
for i in 0 1 2 3;do
    rows=()
    for ((j=i;j<44;j+=4));do rows+=("$j");done
    /usr/bin/time -o "$JET_JUNCTION/$i.time" -f "%e %M" timeout 2400 python -B junction.py 16 extended "${rows[@]}" >"$JET_JUNCTION/$i.log" &
    pids+=("$!")
done
for job in "${pids[@]}";do wait "$job";done
