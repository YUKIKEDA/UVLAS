#!/usr/bin/env bash
source ../aircraft-five-select-rd/environment.sh
export PYTHONPATH=../aircraft-five-batch-rd:../aircraft-five-power-rd:../aircraft-five-select-rd:$PYTHONPATH PRECISE="$RATIO" SELECTED="$RATIO"
timeout 2400 python -B freeze_pair.py 16 extended > "$RATIO/fields.json"
jobs=()
for n in 16 18;do
    for start in 0 1;do
        /usr/bin/time -f '%e %M' -o "$RATIO/$n-$start.time" timeout 2400 python -B direct_mass.py "$n" extended "$start" &
        jobs+=("$!")
    done
done
for pid in "${jobs[@]}";do wait "$pid";done
python -B ratios.py > "$RATIO/result.json"
