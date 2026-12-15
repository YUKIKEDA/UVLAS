#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export JULIA_DEPOT_PATH="$PWD/depot" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if ! test -x julia-1.10.14/bin/julia;then
  curl -fLSs "$(cat julia-url)" -o julia.tar.gz
  sha256sum -c julia-digest
  tar -xzf julia.tar.gz
fi
j="$PWD"/julia-1.10.14/bin/julia
"$j" --project=app --startup-file=no -e 'using Pkg; Pkg.instantiate()'
"$j" --project=app --startup-file=no wing.jl
cmp vl.csv replay/vl.csv
cmp vl_geometry.csv replay/vl_geometry.csv
if [[ $# == 2 ]];then bash probe.sh "$1" "$2";elif [[ $# != 0 ]];then exit 2;fi
python3 -B compare.py
