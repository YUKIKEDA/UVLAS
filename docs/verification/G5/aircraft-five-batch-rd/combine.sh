#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH PRECISE="$BATCH" SELECTED="$BATCH"
jobs=()
for n in 16 18;do
    /usr/bin/time -f '%e %M' -o "$BATCH/reduce$n.time" timeout 2400 python -B reduce_loads.py "$n" extended > "$BATCH/reduce$n.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
