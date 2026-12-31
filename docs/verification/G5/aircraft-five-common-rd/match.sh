#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ "$1" = coupled ];then n=16;else n=7;fi
for direction in 0 1;do
    timeout 2400 python -B match.py "$common/$1" "$n" "$direction" > "$common/$1/$direction.log" &
    if [ "$direction" = 0 ];then forward=$!;else reverse=$!;fi
done
wait "$forward"
wait "$reverse"
