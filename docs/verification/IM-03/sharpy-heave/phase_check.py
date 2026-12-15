"""V03: check circular delay using independent cosine and sine projections."""

from pathlib import Path
from math import atan2, cos, sin, degrees, hypot, tau, fsum
import csv

with Path(__file__).with_name("history.csv").open(newline="") as source:
    records = list(csv.DictReader(source))
rows = [r for r in records if 640 <= int(r["step"]) < 704]
assert [int(r["step"]) for r in rows] == list(range(640, 704))
angle = [tau * i / 64 for i in range(64)]
assert all(
    abs(float(r["heave_m"]) - 0.001 * cos(t)) < 1e-15 for r, t in zip(rows, angle, strict=True)
)


def project(samples):
    a = fsum(y * cos(t) for y, t in zip(samples, angle, strict=True))
    b = -fsum(y * sin(t) for y, t in zip(samples, angle, strict=True))
    return hypot(a, b) / 32, degrees(atan2(b, a))


for col in ("Fz_N", "My_Nm"):
    samples = [float(r[col]) for r in rows]
    amp, phi = project(samples)
    assert amp > 0
    for shift in (0, 1, -1):
        trial = samples[-shift:] + samples[:-shift]
        val, phase = project(trial)
        delta = (phase - phi + 180) % 360 - 180
        assert abs(val - amp) < 1e-12 * amp
        assert abs(delta + shift * 360 / 64) < 1e-10
        assert (abs(delta) < 1e-10) == (shift == 0)
        print(col, shift, amp, phi, delta)
