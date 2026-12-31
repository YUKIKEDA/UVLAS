#!/usr/bin/env bash
set -eu
wing=$1
export SKINRANK="$paired/16" REPLAY="$paired/16"
timeout 2400 python -B ../aircraft-five-skin-rank-rd/interface_rank.py "$wing" > "$paired/16/$wing-rank.json"
timeout 2400 python -B modes.py "$wing" > "$paired/16/$wing-coordinates.json"
bash observe.sh 16 "$wing"
