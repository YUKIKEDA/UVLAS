#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_REUSE"
pids=()
for worker in 0 1 2 3; do
    /usr/bin/time -o "$JET_REUSE/$worker.time" -f "%e %M" timeout 2400 python -B reuse.py 16 extended "$worker" >"$JET_REUSE/$worker.log" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
python -B measure.py > "$JET_REUSE/reuse.json"
