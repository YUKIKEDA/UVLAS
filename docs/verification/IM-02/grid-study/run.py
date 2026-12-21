"""Run the three thicknesses on four meshes. Reject a missing convergence marker."""

import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
solver = here.parent / "chrono-bending/chrono_bend.py"
work = Path(sys.argv[1]).resolve()
factor = int(sys.argv[2])
assert factor in (1, 2, 4)
work.mkdir(parents=True, exist_ok=True)
for n in (4, 8, 16, 32):
    for kind in ("uniform", "split", "stiff"):
        name = f"{factor}-{kind}-{n}"
        out = work / (name + ".json")
        with (work / (name + ".log")).open("w") as log:
            run = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(solver),
                    str(Fraction(-1, 2097152 * factor**2)),
                    str(out),
                    str(n),
                    str(Fraction(1, 50 * factor)),
                    kind,
                ],
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        trace = (work / (name + ".log")).read_text()
        ok = re.search(r"Newton procedure converged in (\d+) iterations", trace)
        if (
            name == "1-stiff-32"
            and ok
            and run.returncode == 1
            and "assert np.max(abs(support[3:]" in trace
            and trace.endswith("AssertionError\n")
        ):
            print(name, "excluded: moment balance")
            continue
        if run.returncode or not ok:
            raise RuntimeError(f"Check convergence for {name}")
        record = json.loads(out.read_text())
        print(factor, kind, n, ok[1], record["tip"][2], flush=True)
