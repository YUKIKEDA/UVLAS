#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_INNER"
pids=()
for worker in 0 1 2 3;do
    /usr/bin/time -o "$JET_INNER/$worker.time" -f "%e %M" timeout 2400 python -B layers.py 16 extended "$worker" > "$JET_INNER/$worker.log" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
