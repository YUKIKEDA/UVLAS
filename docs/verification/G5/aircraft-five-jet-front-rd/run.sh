#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_FRONT"
python -B structure.py 16 extended >"$JET_FRONT/layout.json"
cmp layout.json "$JET_FRONT/layout.json"
bash build.sh 15 4 0
bash build.sh 14 13 12 11
bash build.sh 10 9 8 7
bash build.sh 6 5 3 2
bash build.sh 1
/usr/bin/time -o "$JET_FRONT/tail.time" -f "%e %M" timeout 2400 python -B tail_solution.py 16 extended &
pid=$!
bash solve.sh
wait "$pid"
bash observe.sh
python -B resources.py 16 extended >"$JET_FRONT/resources.json"
