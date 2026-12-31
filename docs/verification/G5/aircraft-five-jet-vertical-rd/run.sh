#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_VERTICAL"
pids=()
for worker in "$@";do
    ids=()
    for ((i=worker;i<44;i+=4));do ids+=("$i");done
    /usr/bin/time -o "$JET_VERTICAL/job$worker.time" -f "%e %M" timeout 2400 python -B panels.py 16 extended "${ids[@]}" > "$JET_VERTICAL/job$worker.log" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
