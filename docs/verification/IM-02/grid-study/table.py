"""Collect a complete Chrono series. A failed balance never supplies a tip value."""

import csv
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

work = Path(sys.argv[1])
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(
    ["factor", "stack", "N", "iterations", "residual", "force_N", "moment_Nm", "tip_z_m", "status"]
)
for factor in (1, 2, 4):
    for stack in ("uniform", "split", "stiff"):
        series = []
        for n in (4, 8, 16, 32):
            key = f"{factor}-{stack}-{n}"
            log = (work / (key + ".log")).read_text()
            it = re.findall(r"Newton procedure converged in (\d+) iterations", log)
            residual = float(re.findall(r"\|R\|_inf = (\S+)", log)[-1])
            force, moment = map(float, re.findall(r"^balance (\S+) (\S+)", log, re.M)[0])
            assert len(it) == 1 and 0 <= residual < 1e-13 and 0 <= force < 1e-13
            row = [factor, stack, n, it[0], residual, force, moment]
            if moment >= 1e-13:
                assert key == "1-stiff-32" and "AssertionError" in log
                writer.writerow(row + ["", "excluded"])
                continue
            assert 0 <= moment < 1e-13 and "Traceback" not in log
            data = json.loads((work / (key + ".json")).read_text())
            assert data["divisions"] == n and data["stack"] == stack
            assert Fraction(data["thickness"]) == Fraction(1, 50 * factor)
            assert Fraction(data["pressure"]) == Fraction(-1, 2097152 * factor**2)
            z = data["tip"][2]
            assert -1 < z < 0
            series.append(z)
            writer.writerow(row + [z, "balanced"])
        assert len(series) >= 3
        for a, b, c in zip(series, series[1:], series[2:]):
            assert 0 < b - c < a - b
