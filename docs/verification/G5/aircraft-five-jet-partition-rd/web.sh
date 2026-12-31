#!/usr/bin/env bash
source environment.sh
mkdir -p "$JET_PART"
calculate() {
  /usr/bin/time -f '%e %M' -o "$JET_PART/$1-$2.time" timeout 2400 python -B pieces.py "$1" extended "$2" "$3" 17 > "$JET_PART/$1-$2.log"
}
calculate 16 0 1 &
first=$!
calculate 18 0 2 &
second=$!
calculate 18 1 2 &
third=$!
wait "$first"
wait "$second"
wait "$third"
