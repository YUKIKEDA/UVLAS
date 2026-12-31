#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_GRAVITY"
pids=()
for i in 0 1 2 3;do
   /usr/bin/time -o "$JET_GRAVITY/vertical$i.time" -f "%e %M" timeout 2400 python -B vertical_weight.py 16 extended "$i" &
   pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
