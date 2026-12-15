"""Check exact differences by differencing both axes in decimal and by synthetic grids."""

import json
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path

import compare_axes as axes


def decimal_rows(folder, d):
    old = json.loads(
        (axes.source.bands.PRIOR / "horseshoes.json").read_bytes(), parse_float=Decimal
    )
    rows = {}
    for i, j in product(range(3), repeat=2):
        m, n = 8 << i, 96 << j
        tag = f"d{d}-m{m}-n{n}"
        path = folder / f"{tag}.json"
        if tag in old:
            if path.exists():
                raise ValueError("Shadowed historical record")
            row = old[tag]["ideal"]
        else:
            row = json.loads(path.read_bytes(), parse_float=Decimal)
        rows[i, j] = [row["Fz"], row["My"], *row["bands"]]
    return rows


def check(rows, i, report):
    count = 0

    def eq(x, y):
        nonlocal count
        if Q(x) != Q(y):
            raise ValueError("Different signed change")
        count += 1

    def sequence(key, j, x, y):
        pair = report[key][j]
        eq(pair["first"], x)
        eq(pair["second"], y)
        eq(Q(pair["ratio"]) * Q(x), y)

    dx = {(a, b): rows[a + 1, b][i] - rows[a, b][i] for a, b in product(range(2), range(3))}
    dy = {(a, b): rows[a, b + 1][i] - rows[a, b][i] for a, b in product(range(3), range(2))}
    for j in range(3):
        sequence("chord", j, dx[0, j], dx[1, j])
        sequence("span", j, dy[j, 0], dy[j, 1])
    for a, b in product(range(2), repeat=2):
        value = report["mixed"][2 * a + b]
        eq(value, dx[a, b + 1] - dx[a, b])
        eq(value, dy[a + 1, b] - dy[a, b])
    ref = abs(rows[1, 2][i])
    prior = max(abs(dx[1, 1]), abs(dx[1, 0]))
    latest = abs(dx[1, 2])
    eq(report["prior_chord"], prior)
    eq(report["new_chord"], latest)
    eq(Q(report["excess"]) * Q(ref), max(0, latest - prior))
    eq(Q(report["mixed_relative"]) * Q(ref), abs(dx[1, 2] - dx[1, 1]))
    return count


def check_update(d, data, updated):
    prior = axes.source.bands.PRIOR
    raw = (prior / "rings.json").read_bytes()
    if (
        sha256(raw).hexdigest()
        != "0b4b9dfab079fb2eca72aaba083ab10679ec67b3cb181d7f702df3467db7c70d"
    ):
        raise ValueError("Wrong finite-wake inputs")
    old = json.loads(raw, parse_float=Decimal)
    core = json.loads((prior / "horseshoes.json").read_bytes(), parse_float=Decimal)

    def entries(row):
        return [row["Fz"], row["My"], *row["bands"]]

    extension = []
    radius = []
    for j, n in enumerate((192, 384), 1):
        tag = f"d{d}-m16-n{n}"
        ring = entries(old[tag])
        inf = entries(core[tag]["finite_core"])
        extension.append([abs(a - b) for a, b in zip(ring, inf, strict=True)])
        radius.append([abs(a - b) for a, b in zip(inf, data[1, j], strict=True)])
    total = []

    maximum = Q(0)

    def near(a, b):
        nonlocal maximum
        maximum = max(maximum, abs(Q(a) - Q(b)))
        if abs(Q(a) - Q(b)) > Q("2e-13"):
            raise ValueError("Wrong recomputed indicator")

    for i, key in enumerate(axes.OUTPUTS):
        c = max(abs(data[2, j][i] - data[1, j][i]) for j in range(3))
        s = abs(data[1, 2][i] - data[1, 1][i])
        v = c + s + max(x[i] for x in extension) + max(x[i] for x in radius)
        near(updated["components"][key], v / abs(data[1, 2][i]))
        total.append(v)
    near(
        updated["band_l2_squared"],
        sum(v * v for v in total[2:]) / sum(v * v for v in data[1, 2][2:]),
    )
    return len(total) + 1, maximum


def audit(folder, report):
    count = 0
    worst = Q(0)
    with localcontext() as ctx:
        ctx.prec = 80
        for d, entry in zip((0, 5), report, strict=True):
            if entry["dihedral"] != d:
                raise ValueError("Exchanged wing")
            rows = decimal_rows(folder, d)
            extra, error = check_update(d, rows, entry["updated"])
            count += extra
            worst = max(worst, error)
            for i, label in enumerate(axes.OUTPUTS):
                count += check(rows, i, entry["changes"][label])
    if count != 1366:
        raise ValueError("Missing row")
    return count, float(worst)


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("Undetected mutation")


def controls():
    additive = {(m, n): Q(m + n) for m, n in product(axes.CHORD, axes.SPAN)}
    separate = axes.compare(additive)
    if any(Q(t) != 0 for t in separate["mixed"]) or Q(separate["excess"]):
        raise ValueError("Separable terms changed the interaction")
    mixed = {(m, n): Q(m * n) for m, n in additive}
    answer = axes.compare(mixed)
    if list(map(Q, answer["mixed"])) != [768, 1536, 1536, 3072] or Q(answer["excess"]) != Q(1, 2):
        raise ValueError("Wrong signed interaction")
    reject(axes.compare, {**mixed, (16, 96): mixed[8, 96]})
    reject(axes.compare, {**mixed, (16, 384): Q(0)})


if __name__ == "__main__":
    controls()
    here = Path(__file__).resolve().parent
    evidence = json.loads((here / "axes.json").read_bytes())
    print("Decimal and rational checks", audit(here / "saved", evidence))
    record = evidence[1]["changes"]["band_17"]
    record["mixed"][-1] = str(-Q(record["mixed"][-1]))
    reject(audit, here / "saved", evidence)
