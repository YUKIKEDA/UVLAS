"""Compare frozen finite-ring refinement and separate line-load sensitivities per band."""

import json
from math import dist, hypot, isfinite

import rings

LABELS = ("Fz", "My", *(f"band_{j + 1}" for j in range(20)))


def vector(row):
    values = [row["Fz"], row["My"], *row["bands"]]
    if len(values) != 22 or not all(isfinite(x) and x != 0 for x in values):
        raise ValueError("Wrong response vector")
    if not (
        0 <= row["residual"] < 1e-11
        and min(row["bands"]) > 0
        and abs(sum(row["bands"]) - row["Fz"]) <= 1e-11 * abs(row["Fz"])
    ):
        raise ValueError("Invalid residual or incomplete band sum")
    return values


def verify(data, d):
    history = json.loads(rings.checked(rings.RECORD))
    expected = next(
        v for v in history["records"] if v.get("side") == "candidate" and v["dihedral"] == d
    )
    first, low, base, high, last = [vector(data[rings.case(m, n, d)]) for m, n in rings.GRIDS]

    def diff(a, b):
        return abs(a / b - 1)

    def pairs(a, b):
        return [diff(i, j) for i, j in zip(a, b, strict=True)]

    span = pairs(base, last)
    chord = pairs(high, base)
    outputs = {
        "span_difference": span[:2],
        "chord_difference": [
            max(x, y) for x, y in zip(chord[:2], pairs(low, first)[:2], strict=True)
        ],
        "contraction": [
            abs((x - y) / (w - x)) for w, x, y in zip(first[:2], base[:2], last[:2], strict=True)
        ],
        "band_max_span_difference": [max(span[2:])],
        "band_max_chord_difference": [max(chord[2:])],
        "band_l2_span_difference": [dist(base[2:], last[2:]) / hypot(*last[2:])],
    }
    outputs["sum_indicator"] = [
        x + y for x, y in zip(span[:2], outputs["chord_difference"], strict=True)
    ]
    differences = [
        abs(value - source)
        for name, items in outputs.items()
        for value, source in zip(
            items, expected[name] if len(items) == 2 else [expected[name]], strict=True
        )
    ]
    if len(differences) != 11 or not max(differences) < 1e-8:
        raise ValueError("Changed closed-wing refinement")
    return max(differences)


def compare(finite, infinite, d):
    cells = [infinite[rings.case(m, n, d)] for m, n in rings.GRIDS]
    first, low, base, high, last = [vector(v["ideal"]) for v in cells]
    early = vector(finite[rings.case(16, 192, d)])
    early_positive = vector(cells[2]["finite_core"])
    closed = vector(finite[rings.case(16, 384, d)])
    positive = vector(cells[-1]["finite_core"])

    def difference(a, b):
        return [abs(x - y) for x, y in zip(a, b, strict=True)]

    def larger(a, b, x, y):
        return [max(i, j) for i, j in zip(difference(a, b), difference(x, y), strict=True)]

    terms = {
        "extension": larger(early, early_positive, closed, positive),
        "core": larger(early_positive, base, positive, last),
        "span": difference(base, last),
        "chord": larger(low, first, high, base),
    }
    total = [sum(col) for col in zip(*terms.values(), strict=True)]
    rows = []
    for name, values in [*terms.items(), ("sum", total)]:
        scaled = [value / abs(ref) for value, ref in zip(values, last, strict=True)]
        rows.append(
            {
                "source": name,
                "relative": dict(zip(LABELS, scaled, strict=True)),
                "band_max": max(scaled[2:]),
                "band_l2": hypot(*values[2:]) / hypot(*last[2:]),
            }
        )
    ratios = {}
    for label, a, b, c in zip(LABELS, first, base, last, strict=True):
        if a == b:
            raise ValueError("Indeterminate span increment")
        ratios[label] = (c - b) / (b - a)
    return {
        "dihedral": d,
        "closed_indicator_max_change": verify(finite, d),
        "changes": rows,
        "ideal_span_ratio": ratios,
    }


def evaluate(finite, infinite):
    expected = {rings.case(m, n, d) for d in (0, 5) for m, n in rings.GRIDS}
    if set(finite) != expected or set(infinite) != expected:
        raise ValueError("Incomplete grid series")
    return {
        "comparisons": [compare(finite, infinite, d) for d in (0, 5)],
        "continuum_certified": False,
    }


if __name__ == "__main__":
    data = [
        json.loads((rings.HERE / name).read_bytes()) for name in ("rings.json", "horseshoes.json")
    ]
    print(json.dumps(evaluate(*data), indent=2, sort_keys=True, allow_nan=False))
