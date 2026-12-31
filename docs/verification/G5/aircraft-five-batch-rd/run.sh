#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
source group.sh
export PYTHONPATH=../aircraft-five-select-rd:$PYTHONPATH PRECISE="$BATCH" SELECTED="$BATCH"
timeout 2400 python -B solve_check.py 16 extended
/usr/bin/time -f "%e %M" -o "$BATCH/prepare.time" timeout 2400 python -B batch.py prepare extended
for n in 16 18;do
    jobs=()
    for row in {0..15};do
        /usr/bin/time -f '%e %M' -o "$BATCH/q$n-$row.time" timeout 2400 python -B batch.py "$n" extended "$row" &
        jobs+=("$!")
        if (( ${#jobs[@]} >= ${BATCH_WORKERS:-4} )); then wait_group; fi
    done
    wait_group
done
