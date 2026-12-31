#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_SPAN"
pids=()
for n in 16 18;do
    /usr/bin/time -o "$JET_SPAN/root$n.time" -f '%e %M' timeout 2400 python -B root.py "$n" extended > "$JET_SPAN/root$n.log" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
python -B support.py 16 extended > "$JET_SPAN/support.json"
JET_SPAN="$JET_SPAN/root" python -B collect.py 16 extended > "$JET_SPAN/root.json"
