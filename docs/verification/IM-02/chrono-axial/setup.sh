#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p env site
fetch(){
 if [[ ! -f "$1" ]];then curl -fLsS --retry 2 "$2" -o "$1";fi
 printf '%s  %s\n' "$3" "$1"|sha256sum -c -
}
fetch chrono.conda https://conda.anaconda.org/projectchrono/linux-64/pychrono-10.0.0-py312h98ab86c_1198.conda 988e6abf4325f33b03c00a6b863f238e494096ac6e2c2e2352fbc9d2d09c5f4e
fetch yaml.conda https://conda.anaconda.org/conda-forge/linux-64/yaml-cpp-0.8.0-h54a6638_1.conda 425808ebd2a20bfc460995293995e1fa0510e93c300535e2ec3622bd3d84288c
fetch numpy.whl https://files.pythonhosted.org/packages/8c/3d/1e1db36cfd41f895d266b103df00ca5b3cbe965184df824dec5c08c6b803/numpy-2.2.6-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl fd83c01228a688733f1ded5201c678f0c53ecc1006ffbc404db9f7a899ac6249
unzip -p chrono.conda 'pkg-*.tar.zst'|zstd -dq|tar -C env -xf - -T "$PWD/extract.paths"
unzip -p yaml.conda 'pkg-*.tar.zst'|zstd -dq|tar -C env -xf - --wildcards 'lib/libyaml-cpp.so*'
python3 -m zipfile -e numpy.whl site
