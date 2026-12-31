#!/usr/bin/env bash
source environment.sh
jobs=()
for n in 16 18;do
    /usr/bin/time -f '%e %M' -o "$BATCH/collect$n.time" timeout 2400 python -B check_work.py "$n" extended > "$BATCH/collect$n.json" &
    jobs+=("$!")
done
for pid in "${jobs[@]}";do wait "$pid";done
/usr/bin/time -f '%e %M' -o "$BATCH/joint.time" timeout 2400 python -B ../aircraft-five-batch-rd/compare_joint.py > "$BATCH/report.json"
