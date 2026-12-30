#!/usr/bin/env bash
set -euo pipefail
bash compile.sh
export PYTHONPATH=../spar-trace-coeff-rd
jobs=()
for group in 3 4 5 6; do
    case "$group" in
        3) sets=("0 16 8 1 15" "1 7 7 0 6");;
        4) sets=("0 24 4 1 23" "1 11 4 0 10");;
        5) sets=("0 24 6 1 19");;
        6) sets=("0 24 8 1 12" "0 32 4 1 6");;
    esac
    for line in "${sets[@]}";do
        read -r t s c a b <<<"$line"
        for ((i=a;i<=b;i++)); do echo "$t $s $c $i";done
    done >"$trial/$group.in"
    /usr/bin/time -f "%e %M" -o "$trial/$group.coeff" timeout 2400 "$trial/strips" <"$trial/$group.in" | /usr/bin/time -f "%e %M" -o "$trial/$group.rank" timeout 2400 python -B rank.py >"$trial/$group.csv" &
    jobs+=("$!")
done
for job in "${jobs[@]}"; do wait "$job"; done
