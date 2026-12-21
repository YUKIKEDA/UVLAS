"""Check static beam coordinates directly against the circular-arc solution."""

import re
import sys
from decimal import Decimal as D
from decimal import localcontext
from math import factorial
from pathlib import Path


def series(x: D, odd: int) -> D:
    if not x:
        return D(1 - odd)
    return sum(
        (
            D(-1) ** k * x ** (2 * k + odd) / D(factorial(2 * k + odd))
            for k in range(65)
        ),
        D(0),
    )


def compare(source: Path) -> None:
    text = source.read_text(encoding="utf-8").split("void check_chain_order(", 1)[1]
    reference = text.split("reference{{", 1)[1].split("}};", 1)[0]
    rows = re.findall(r'\{\s*"([^"]+)",\s*"([^"]+)",\s*"([^"]+)"\s*\}', reference)
    assert len(rows) == 5
    height, width, young = D("0.1"), D("0.2"), D(1_000_000)
    axial = 20 / (young * height * width)
    curvature_y = 3600 / (young * height * width**3)
    curvature_z = -900 / (young * width * height**3)
    assert axial == D("0.001")
    assert curvature_y == -curvature_z == D("4.5")
    assert D("4.5") ** 130 / factorial(130) < D("1e-130")
    for i, row in enumerate(rows):
        s = D(i) / 4
        x, y, z = map(D, row)
        assert y == 0
        for k, orientation in [(curvature_y, -1), (curvature_z, 1)]:
            arc_x = series(k * s, 1) / k
            offset = orientation * (1 - series(k * s, 0)) / k
            assert abs(arc_x - x) < D("1e-48")
            assert abs(offset - z) < D("1e-48")
        print(f"s={s} x_axial={s * (1 + axial)} x_arc={x} transverse={z}")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 65
        compare(Path(sys.argv[1]))
