#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_AXIS"
pids=()
for n in 16 18;do
    /usr/bin/time -o "$JET_AXIS/$n.time" -f '%e %M' timeout 2400 python -B check_axis.py "$n" extended > "$JET_AXIS/$n.log" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
python -B check_axis.py 0 extended > "$JET_AXIS/result.json"
