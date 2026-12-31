#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_MOMENT"
pids=()
for n in 16 18;do
    for ribs in 0 1;do
        /usr/bin/time -o "$JET_MOMENT/inside$n-$ribs.time" -f '%e %M' timeout 2400 python -B interior.py "$n" extended "$ribs" > "$JET_MOMENT/inside$n-$ribs.log" &
        pids+=("$!")
    done
done
for pid in "${pids[@]}";do wait "$pid";done
