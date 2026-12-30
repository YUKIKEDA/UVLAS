"""Test the probe bounds by exact rational replay on a controlled near dependence."""

from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from transfer import UNIT, amplitude, apply, convert, decompose
from volume import extract


def verify():
    power = 10**32
    trace = [{1: 3 * power, 4: 1}, {1: 3 * power, 4: -1}]
    vol = [{1: 7}, {2: -5}]
    scales = [Fraction(3 * power, 7), Fraction(3 * power, 5)]
    a = [convert(col, 1, 3 * power) for col in trace]
    v = [
        convert(col, ratio.numerator, ratio.denominator * 3 * power)
        for col, ratio in zip(vol, scales, strict=True)
    ]
    i, goal, weights = decompose(a)
    assert i == 1
    with TemporaryDirectory() as temp:
        path = Path(temp) / "sample.trace"
        path.write_text("".join(f"1 {c[1]} 4 {c[4]}\n" for c in trace))
        reference = extract(path, 448, keep=True)
        assert list(reference.values())[i] == goal
    approx, ea = apply(a, weights)
    image, ev = apply(v, weights)
    x, y = weights
    exact_a = (abs(x + y) + Fraction(abs(x - y), 3 * power)) * UNIT
    exact_v = (abs(x) + abs(y)) * UNIT
    assert abs(exact_a - amplitude(approx)) <= ea and abs(exact_v - amplitude(image)) <= ev
    lower = Fraction(amplitude(image) - ev, amplitude(approx) + ea)
    assert 10**31 < lower <= exact_v / exact_a
    wrong = apply(a, [x, -y])[0]
    assert Fraction(amplitude(image), amplitude(wrong)) < 2


if __name__ == "__main__":
    verify()
