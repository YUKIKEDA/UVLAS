#!/usr/bin/env bash
source environment.sh
pids=()
for job in 0 1 2 3;do
    /usr/bin/time -o "$JET_FRONT/obs$job.time" -f "%e %M" timeout 2400 python -B observed.py 16 extended "$job" &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
python -B observed.py 16 extended summary >"$JET_FRONT/fields.json"
