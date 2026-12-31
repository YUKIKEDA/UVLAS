#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_BALANCE"
pids=()
for worker in "$@";do
    /usr/bin/time -o "$JET_BALANCE/gravity$worker.time" -f "%e %M" timeout 2400 python -B gravity_current.py 16 extended "$worker" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
