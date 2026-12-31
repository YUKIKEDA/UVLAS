#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_GRAVITY"
pids=()
for i in 0 1 2 tail;do
   /usr/bin/time -o "$JET_GRAVITY/obs$i.time" -f "%e %M" timeout 2400 python -B linear_observations.py 16 extended "$i" &
   pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
python -B linear_observations.py 16 extended summary > "$JET_GRAVITY/observed.json"
