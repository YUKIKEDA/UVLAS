#!/usr/bin/env bash
source environment.sh
/usr/bin/time -f '%e %M' -o "$BATCH/prepare.time" timeout 2400 python -B ../aircraft-five-batch-rd/batch.py prepare extended
for n in 16 18;do
    jobs=()
    for i in 0 1 2 3;do
        /usr/bin/time -f '%e %M' -o "$BATCH/q$n-$i.time" timeout 2400 python -B recompute.py "$n" extended "$i" &
        jobs+=("$!")
    done
    for pid in "${jobs[@]}";do wait "$pid";done
done
