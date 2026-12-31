#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH
export REPLAY="$PGFIRST"
jobs=()
for n in 16 18;do
    export SKINRANK="$PRODUCT/$n"
    /usr/bin/time -f '%e %M' -o "$POWER/eighth$n.time" timeout 2400 python -B eighth.py > "$POWER/eighth$n.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
