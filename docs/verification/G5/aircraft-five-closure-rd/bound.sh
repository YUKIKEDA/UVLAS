#!/usr/bin/env bash
source environment.sh
jobs=()
for n in 16 18;do
    export SKINRANK="$CLOSURE/$n"
    /usr/bin/time -f '%e %M' -o "$CLOSURE/bound$n.time" timeout 2400 python -B bound.py > "$CLOSURE/bound$n.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
