#!/usr/bin/env bash
source environment.sh
export PYTHONPATH=../aircraft-five-jet-chain-rd:$PYTHONPATH
/usr/bin/time -o "$JET_CURVE/correct.time" -f "%e %M" timeout 4800 nice -n 15 python -B correct.py 16 extended
