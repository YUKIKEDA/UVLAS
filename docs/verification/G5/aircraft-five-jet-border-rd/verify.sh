#!/usr/bin/env bash
source environment.sh
pid=()
for task in connected eliminate;do
    /usr/bin/time -o "$JET_BORDER/$task.time" -f "%e %M" timeout 2400 python -B "$task.py" 16 extended >"$JET_BORDER/$task.json" &
    pid+=("$!")
done
for job in "${pid[@]}";do wait "$job";done
python -B summarize.py 16 extended > "$JET_BORDER/strips.json"
