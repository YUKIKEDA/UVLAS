#!/usr/bin/env bash
source environment.sh
bash web.sh &
web=$!
bash rib.sh 18-17 16-20 &
one=$!
wait "$web"
bash rib.sh 18-18 16-19 &
two=$!
bash rib.sh 18-19 16-18 &
three=$!
bash rib.sh 18-20 16-17 &
four=$!
for pid in "$one" "$two" "$three" "$four"; do wait "$pid"; done
/usr/bin/time -f '%e %M' -o "$JET_PART/whole.time" timeout 2400 python -B summarize.py 16 extended > "$JET_PART/whole.json"
