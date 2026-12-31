#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_REUSE"
pids=()
for worker in 0 1 2 3; do
    /usr/bin/time -o "$JET_REUSE/block$worker.time" -f "%e %M" timeout 2400 python -B blocks.py 16 extended "$worker" >"$JET_REUSE/block$worker.log" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
/usr/bin/time -o "$JET_REUSE/solve.time" -f "%e %M" timeout 2400 python -B recover.py > "$JET_REUSE/solve.json"
