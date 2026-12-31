#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_SPAN"
pids=()
for n in 16 18;do
    /usr/bin/time -o "$JET_SPAN/$n.time" -f '%e %M' timeout 2400 python -B span.py "$n" extended > "$JET_SPAN/$n.log" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
/usr/bin/time -o "$JET_SPAN/collect.time" -f "%e %M" timeout 2400 python -B collect.py 16 extended > "$JET_SPAN/result.json"
