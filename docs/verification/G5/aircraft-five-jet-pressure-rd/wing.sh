#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PRESSURE"
pids=()
for worker in 0 1 2;do
    ids=()
    for ((i=worker;i<16;i+=3));do ids+=("$i");done
    /usr/bin/time -o "$JET_PRESSURE/wing$worker.time" -f "%e %M" timeout 2400 python -B pressure.py 16 extended "${ids[@]}" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
