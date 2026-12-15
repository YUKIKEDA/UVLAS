"""Independent section-law, circular-arc and endpoint-work checks for S28."""

from __future__ import annotations

import math
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path


def series(x: D, odd: int) -> D:
    # 65 nonzero terms. From here on, the ratio is below 4.5²/(131*132).
    return sum(
        (D(-1) ** k * x ** (2 * k + odd) / D(math.factorial(2 * k + odd)) for k in range(65)),
        D(0),
    )


def main() -> None:
    lines = Path(__file__).with_name("s28.patch").read_text(encoding="utf-8")
    with localcontext() as context:
        context.prec = 65
        h, b, young = D("0.1"), D("0.2"), D(1_000_000)
        epsilon = 20 / (young * h * b)
        curvature = 300 / (young * h * b**3 / 12)
        assert epsilon == D("0.001")
        assert curvature == D("4.5")
        assert D("4.5") ** 130 / math.factorial(130) < D("1e-130")
        for station in (D("0.5"), D("1")):
            angle = curvature * station
            x = series(angle, 1) / curvature
            z = -(1 - series(angle, 0)) / curvature
            assert f'"{x}"' in lines and f'"{z}"' in lines
            print(f"s={station}, extension x={station * (1 + epsilon)}, arc x={x}, z={z}")
        # Initial end and final end of each member, ordered by physical station.
        for force, moment in ((20, 0), (0, 300)):
            for end, sign in enumerate((-1, 1, -1, 0)):
                fx = sign * force
                my = sign * moment
                # The axial arm has y=1, z=2. For pure bending the end force is zero.
                my_origin, mz_origin = my + 2 * fx, -fx
                origin_work = fx + 2 * my_origin + mz_origin
                point_work = (1 + 2 * 2 - 1) * fx + 2 * my
                assert origin_work == point_work
                print(
                    f"{end}: Fx={fx}, My={my}, My(O)={my_origin}, "
                    f"Mz(O)={mz_origin}, W={origin_work}"
                )


if __name__ == "__main__":
    main()
