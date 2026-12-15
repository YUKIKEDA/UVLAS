"""Build an isolated R-05 CLI probe. The source tree is read-only."""

import shlex
import subprocess as sp
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
work = Path(sys.argv[2]).resolve()
build = Path(sys.argv[1]).resolve()
work.mkdir(exist_ok=True, parents=True)
src = build.parents[2] / "src/coupling/case_pg_flat_trial.cpp"
s = src.read_text()
anchor = "                        account(math, gradient.work);\n                        const auto slots = volume_rationals(gradient);"
assert s.count(anchor) == 1
probe = """
                        if (k == 0) {
                            static unsigned count_seen=0;
                            std::cerr << "V " << count_seen << ' ' << gradient.volume << ' '
                                      << gradient.triangle << ' ' << gradient.layer.value() << ' '
                                      << pg::detail::ExactFactory::value(gradient.jacobian_cubic_metres) << '\\n';
                            for(const auto& term: gradient.terms.values()) {
                                bool nonzero = false;
                                for(const auto& a:term.tensor) nonzero |= a.sign() != 0;
                                if(!nonzero) continue;
                                std::cerr << "T " << term.u << ' ' <<term.v << ' ' <<term.depth;
                                for(const auto& a:term.tensor) std::cerr << ' ' <<pg::detail::ExactFactory::value(a);
                                std::cerr << '\\n';
                            }
                            std::cerr<<"END"<<std::endl;
                            if(++count_seen==2) std::exit(0);
                        }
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
obj = str(work / "probe.o")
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
args[args.index("-o") + 1] = str(work / "probe")
args.insert(args.index("libuvlas_app_recovery.a"), obj)
sp.run(args, cwd=build, check=True)
sp.run(
    [
        work / "probe",
        "run",
        root / "input/case.json",
        "--si-requirements",
        root / "input/requirements.json",
    ],
    cwd=work,
    stderr=(work / "gradients.txt").open("w"),
    check=True,
)
(root / "gradients.txt").write_bytes((work / "gradients.txt").read_bytes())
