#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
source group.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH PRECISE="$BATCH" SELECTED="$BATCH"
jobs=()
for n in 16 18;do
    for start in 0 4 8 12;do
        timeout 2400 python -B single.py "$n" extended "$start" &
        jobs+=("$!")
        if (( ${#jobs[@]} >= ${BATCH_WORKERS:-4} )); then wait_group; fi
    done
done
wait_group
