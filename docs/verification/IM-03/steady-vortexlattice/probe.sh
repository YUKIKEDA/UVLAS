#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
base=${1:?source_root}
build=${2:?release_build}
target=uvlas_test_coupling_finite_wing_steady_fw_v01
ninja -C "$build" -t commands "$target" > buildcmd
python3 - "$base" "$build" "$target" <<'PY'
from pathlib import Path
import sys,shlex,subprocess
base,build=map(Path,sys.argv[1:3])
src='tests/coupling/finite_wing_steady_test.cpp'
s=(base/src).read_text()
needle='        observed[i] = observe(loads, sample, origin, ux / velocity_scale, uz / velocity_scale,'
assert s.count(needle)==1
i=s.index('        if (condition.span_reference',s.index(needle))
out=Path('instrumented.cpp').resolve()
out.write_text('#include <iostream>\n#include <iomanip>\n'+s[:i]+'''        std::cout << "A12," << alpha << std::setprecision(17);
        for (const auto& scalar : {observed[i].lift, observed[i].drag, unpack_vector(loads.total_moment())[1]}) {
            std::cout << "," << scalar.center.convert_to<double>() << "," << scalar.radius.convert_to<double>();
        }
        std::cout << "\\n";
'''+s[i:])
cmd=Path("buildcmd").read_text().splitlines()
compile=shlex.split(next(l for l in cmd if ' -c ' in l and l.endswith(src)))
obj=Path('a12.o').resolve()
binary=Path('a12').resolve()
old=compile[compile.index('-o')+1]
for x in compile:
 if x.startswith('-DUVLAS_FINITE_WING_') and x.endswith('.json"'):
  p=Path(x.split('"')[1]);assert p.read_bytes()==(base/'tests/aero/fixtures'/p.name).read_bytes()
compile=compile[:compile.index('-MD')]+['-I'+str((base/src).parent),'-o',str(obj),'-c',str(out)]
link=shlex.split(cmd[-1].split('&&')[1]);link[link.index(old)]=str(obj);link[link.index('-o')+1]=str(binary)
for command in (compile,link):subprocess.run(command,cwd=build,check=True)
PY
./a12 --rng-seed 19 > uvlas.log
grep -E '^A12|All tests' uvlas.log
