#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH PRECISE="$BATCH" SELECTED="$BATCH"
jobs=()
for first in 0 1 2 3;do
    /usr/bin/time -f '%e %M' -o "$BATCH/gram$first.time" timeout 2400 python -B member_gram.py 16 extended "$first" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
