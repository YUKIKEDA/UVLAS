#!/usr/bin/env bash
source environment.sh
pids=()
for k in 0 1 2 3;do
    /usr/bin/time -o "$JET_BORDER/field$k.time" -f "%e %M" timeout 2400 python -B field_error.py 16 extended "$k" &
    pids+=("$!")
done
for job in "${pids[@]}";do wait "$job";done
/usr/bin/time -o "$JET_BORDER/energy.time" -f "%e %M" timeout 2400 python -B field_error.py 16 extended summary >"$JET_BORDER/error.json"
