"""Export G4 PG mapping inputs and expected extra equation widths."""

import sys
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

from mapping_widths import column, fixture, magnitude, up


def emit(paths, panels):
    data = fixture(paths, panels)
    sites = defaultdict(list)
    for path in paths:
        with Path(path).open() as rows:
            for line in rows:
                if line.startswith("site "):
                    _, key, *values = line.split()
                    sites[int(key)].append(list(map(Q, values)))
    if panels == 1:
        data["physics"] = [[Q(3, 4), Q(1, 2), Q(5, 4)]]
    radius, step, density = data["physics"][0]
    rate = 3 / (2 * step)
    count = 2 * (panels + 1)
    size = count + panels
    order = 216 + panels + 3 * count
    if sorted(sites) != list(range(order)) or any(
        len(v) != 2 * size or v[:size] != sites[0][:size] for v in sites.values()
    ):
        raise ValueError("inconsistent PG sites")
    base = sites[0][:size]
    shape = data["shape"]
    print(
        panels,
        radius,
        step,
        density,
        *data["wind"][0],
        max(abs(g[0]) for g in data["gamma"]),
    )
    for i, *p in data["point"]:
        print(i, *p)
    for name in ("triangle", "edge", "station"):
        for row in data[name]:
            print(*row)
    for row in shape:
        print(*row[:count])
    for j in range(order + 1):
        errors = data["gap"] if j == order else sites[j][size:]
        if j == order:
            dg = max(abs(g[1]) for g in data["gamma"])
            direction = [
                up(
                    sum(
                        abs(a) * magnitude(f)
                        for a, f in zip(row, data["free"], strict=True)
                    )
                )
                for row in zip(*shape, strict=True)
            ]
            wake = [magnitude(v[1:]) for v in data["material"]]
        else:
            dg = int(216 <= j < 216 + panels)
            direction = (
                list(map(abs, shape[j // 3])) if j < 216 else [0] * (count + 3 * panels)
            )
            wake = [int((j - 216 - panels) // 3 == i) for i in range(count)]
        print(dg, rate * dg, *wake)
        for i in range(size):
            k = i if i < count else count + 3 * (i - count)
            loc = direction[k]
            for offset, h in ((0, loc), (3, rate * loc)):
                print(
                    h,
                    magnitude(base[i][offset : offset + 3]),
                    magnitude(errors[i][offset : offset + 3]),
                )
            if i >= count:
                for offset, h in ((6, direction[k + 1]), (9, direction[k + 2])):
                    print(
                        h,
                        magnitude(base[i][offset : offset + 3]),
                        magnitude(errors[i][offset : offset + 3]),
                    )
        print(*column(data, base, errors, j))


if __name__ == "__main__":
    sys.set_int_max_str_digits(50000)
    emit(sys.argv[2:], int(sys.argv[1]))
