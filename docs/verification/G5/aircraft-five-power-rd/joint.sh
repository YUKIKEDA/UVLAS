#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH
export REPLAY="$PGFIRST"
jobs=()
for n in 16 18;do
    export SKINRANK="$PRODUCT/$n"
    /usr/bin/time -f '%e %M' -o "$POWER/candidates$n.time" timeout 2400 python -B candidates.py &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
timeout 2400 python -B joint.py > "$POWER/joint.json"
