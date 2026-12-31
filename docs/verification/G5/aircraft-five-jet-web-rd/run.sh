#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_WEB"
measure() {
    /usr/bin/time -o "$JET_WEB/$1.time" -f '%e %M' timeout 2400 python -B web_action.py 16 extended "$1"
}
measure pilot
pids=()
for k in 0 1 2 3; do
    measure "$k" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
/usr/bin/time -o "$JET_WEB/whole.time" -f '%e %M' timeout 2400 python -B combined.py 16 extended > "$JET_WEB/whole.json"
