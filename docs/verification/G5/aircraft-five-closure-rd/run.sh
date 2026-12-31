#!/usr/bin/env bash
source environment.sh
for n in 16 18;do
    export SKINRANK="$CLOSURE/$n"
    mkdir -p "$SKINRANK"
    jobs=()
    for start in 0 1 2 3;do
        /usr/bin/time -f '%e %M' -o "$SKINRANK/$start.time" timeout 2400 python -B strip_factor.py "$n" extended "$start" > "$SKINRANK/$start.jsonl" &
        jobs+=("$!")
    done
    for pid in "${jobs[@]}";do wait "$pid";done
done
