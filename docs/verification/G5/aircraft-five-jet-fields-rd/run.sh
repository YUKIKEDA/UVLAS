#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_FIELDS"
measure() {
    /usr/bin/time -o "$JET_FIELDS/$1.time" -f '%e %M' timeout 2400 python -B apply_fields.py 16 extended "$1" > "$JET_FIELDS/$1.json"
}
measure pilot
pids=()
for k in 0 1 2 3; do
    measure "$k" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
measure whole
