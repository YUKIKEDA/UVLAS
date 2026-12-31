#!/usr/bin/env bash
source environment.sh
export REPLAY="$PGFIRST"
jobs=()
for n in 16 18;do
    export SKINRANK="$PRODUCT/$n"
    /usr/bin/time -f '%e %M' -o "$SELECTED/bound$n.time" timeout 2400 python -B screen.py > "$SELECTED/bound$n.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
