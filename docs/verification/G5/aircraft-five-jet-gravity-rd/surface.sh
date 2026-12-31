#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_GRAVITY"
pids=()
for i in 0 1 2 3;do
   /usr/bin/time -o "$JET_GRAVITY/skin$i.time" -f "%e %M" timeout 2400 python -B surface_load.py 16 extended "$i" &
   pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
