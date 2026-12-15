"""Compare SHARPy samples to UVLAS harmonic coefficients at the same times."""

import cmath
import csv
import sys
from math import cos, degrees, isclose, isfinite, pi, sin
from pathlib import Path

with Path(sys.argv[1]).open() as f:
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 64
assert n in (32, 64, 128)
assert len(rows) == 2 * n + 1 and all(isfinite(x) for r in rows for x in r.values())
amp = 0.001
omega = 2 * 0.2 * 20 / 1.114285714285714
for step, row in enumerate(rows, 9 * n):
    a = omega * row["time_s"]
    assert row["step"] == step and abs(a - step * 2 * pi / n) < 1e-12
    assert abs(amp * cos(a) - row["heave_m"]) < 1e-15
    assert abs(-omega * amp * sin(a) - row["velocity_m_s"]) < 1e-15
    for q in ("Fx_N", "Fy_N", "Fz_N", "Mx_Nm", "My_Nm", "Mz_Nm"):
        assert isclose(row[q], row["steady_" + q] + row["dynamic_" + q], abs_tol=1e-13)

prod = {}
for line in Path(sys.argv[2]).read_text().splitlines():
    if line.startswith("A14 "):
        _, q, x, y, rx, ry = line.split()
        assert q not in prod and 0 <= float(rx) <= 1e-8 and 0 <= float(ry) <= 1e-8
        prod[q] = complex(float(x), float(y))
assert prod.keys() == {"0", "1"}
for i, q in enumerate(("Fz_N", "My_Nm")):
    u = prod[str(i)]
    sh = [r[q] for r in rows[n:-1]]
    phase = [cmath.exp(1j * omega * r["time_s"]) for r in rows[n:-1]]
    us = [amp * (u * z).real for z in phase]

    def harmonic(signal, phase=phase):
        return (
            2
            / n
            / amp
            * sum(v * z.conjugate() for v, z in zip(signal, phase, strict=True))
        )

    s = harmonic(sh)
    assert abs(harmonic(us) - u) < 1e-9
    assert abs(s) > 0
    print(q)
    print("SHARPy", s, abs(s), degrees(cmath.phase(s)))
    print("UVLAS", u, abs(u), degrees(cmath.phase(u)))
    print(
        "amplitude delta [%], phase delta [deg]",
        100 * (abs(s / u) - 1),
        degrees(cmath.phase(s / u)),
    )
    print("max sample delta", max(abs(a - b) for a, b in zip(sh, us, strict=True)))
    print(
        "max cycle delta", max(abs(a - b[q]) for a, b in zip(sh, rows[:n], strict=True))
    )
