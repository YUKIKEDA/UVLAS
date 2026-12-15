"""Record the primary abscissae and weights used to certify the R-05 case."""

import json
import re
import shlex
import subprocess as sp
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
work = Path(sys.argv[2]).resolve()
build = Path(sys.argv[1]).resolve()
work.mkdir(exist_ok=True, parents=True)
src = build.parents[2] / "src/coupling/case_pg_flat_quadrature.cpp"
s = src.read_text()
n = {
    k: list(
        map(
            int,
            re.findall("[0-9]+", re.search("nodes_" + k + r"\{([^}]+)", s).group(1)),
        )
    )
    for k in ("37", "36", "8")
}

anchor = "                return CasePgFlatQuadrature{identity, std::move(rules), math.info()};"
assert s.count(anchor) == 1
probe = """
                for(auto i:{HigherSurface,Surface,Thickness}){
                    const auto& r=rules[i].values().front();
                    std::cerr<<rules[i].size()<<' '<<pg::detail::ExactFactory::value(r.coordinate)
                             <<' '<<pg::detail::ExactFactory::value(r.weight)<<std::endl;
                }
                std::exit(0);
"""
p = work / src.name
p.write_text(
    '#include<iostream>\n#include "exact_polynomial_detail.hpp"\n'
    + s.replace(anchor, probe + anchor)
)
cmds = sp.check_output(
    ["ninja", "-t", "commands", "uvlas"], cwd=build, text=True
).splitlines()
args = shlex.split(next(x for x in cmds if x.endswith(" -c " + str(src))))
obj = str(work / "rule.o")
sp.run(
    args[: args.index("-MD")]
    + [
        "-I" + str(src.parent),
        "-I" + str(src.parent.parent / "structure"),
        "-c",
        str(p),
        "-o",
        obj,
    ],
    cwd=build,
    check=True,
)
args = shlex.split(cmds[-1].split(" && ")[1])
args[args.index("-o") + 1] = str(work / "rule")
args.insert(args.index("libuvlas_app_recovery.a"), obj)
sp.run(args, cwd=build, check=True)
sp.run(
    [
        work / "rule",
        "run",
        root / "input/case.json",
        "--si-requirements",
        root / "input/requirements.json",
    ],
    cwd=work,
    stderr=(work / "rule.txt").open("w"),
    check=True,
)
(root / "rule.txt").write_bytes((work / "rule.txt").read_bytes())
(root / "nodes.json").write_text(json.dumps(n) + "\n")
