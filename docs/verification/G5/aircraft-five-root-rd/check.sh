#!/usr/bin/env bash
set -eu
ulimit -v 2097152
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=$whole
if test "$1" = early;then
    test -s "$whole/early0.gap"
    test -s "$whole/early1.gap"
    mkdir -p "$whole/early"
    dir=$whole/early
    command=recover.py
elif test "$1" = late;then
    command=assemble.py
else
    exit 1
fi
/usr/bin/time -o "$dir/assemble.time" -f '%e %U %S %M' timeout 2400 python -B "$command" "$strip" "$common" "$whole" > "$dir/assemble.json"
for tool in load trace;do
    /usr/bin/time -o "$dir/$tool.time" -f '%e %U %S %M' timeout 2400 python -B "$tool.py" "$strip" "$common" "$dir" > "$dir/$tool.json"
done
