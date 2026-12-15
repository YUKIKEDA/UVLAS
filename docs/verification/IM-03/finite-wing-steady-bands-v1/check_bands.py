"""Check the finite horseshoe assembly, infinite legs and stored sensitivity calculation."""

import json
from fractions import Fraction as Q
from math import pi

import horseshoes as h
import numpy as np
import rings
from scipy.integrate import quad


def close_pair(actual, expected, scale):
    error = np.max(np.abs(actual - expected))
    if not error <= scale:
        raise ValueError("Different influence or response")
    return float(error)


def rejected(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("Missed deliberate change")


def bounded(d, core):
    m, n = 4, 12
    old = rings.frozen()(m, n, d, eps=core, length=rings.LENGTH)
    a = h.matrix(h.grid(m, n, d), core, rings.LENGTH)
    changed = a.copy()
    # Unit circulation on a ring contributes opposite signs on the next row.
    a[:, :-n] -= a[:, n:]
    changed[:, :-n] += changed[:, n:]
    rejected(close_pair, changed, old["A"], 1e-10)
    value = h.run(m, n, d, core, rings.LENGTH)
    rings.observe(value)
    return [
        close_pair(a, old["A"], 1e-10),
        close_pair(value["horse"], old["horse"], 1e-9),
        close_pair(value["bands"], old["bands"], 1e-8),
    ]


def infinite(d, core):
    left, right, probes, normal = h.grid(4, 12, d)
    actual = h.matrix((left, right, probes, normal), core)
    maximum = 0
    e = np.array([1.0, 0.0, 0.0])
    for i, j in ((0, 0), (0, 11), (1, 43), (25, 23), (36, 1), (47, 47)):

        def integrate(start, direction, end, p=probes[i], unit=normal[i]):
            r = p - start
            numerator = np.cross(direction, r) @ unit

            def speed(t):
                v = r - t * direction
                return numerator / (v @ v + core * core) ** 1.5

            result, error = quad(speed, 0, end, epsabs=1e-11, epsrel=1e-12, limit=256)
            if not error < 1e-9:
                raise ValueError("Inaccurate integral")
            return result

        edge = integrate(left[j], right[j] - left[j], 1)
        wake = integrate(right[j], e, np.inf) - integrate(left[j], e, np.inf)
        maximum = max(maximum, close_pair(actual[i, j], (edge + wake) / (4 * pi), 1e-10))
        rejected(close_pair, actual[i, j], (edge - wake) / (4 * pi), 1e-10)
    return maximum


def weights(records, d, kind):
    # Read the stored decimals as exact rational values. Sum signed differences per component.
    def get(m, n):
        obj = records[f"d{d}-m{m}-n{n}"]
        if kind:
            obj = obj[kind]
        return dict(
            Fz=obj["Fz"], My=obj["My"], **{f"band_{i}": v for i, v in enumerate(obj["bands"], 1)}
        )

    return get


def audit(finite, infinite, report):
    maximum = Q(0)

    def check(x, y):
        nonlocal maximum
        maximum = max(maximum, abs(x - y))
        if abs(x - y) > Q("2e-13"):
            raise ValueError("Output differs from rational calculation")

    count = 0
    for d, entry in zip((0, 5), report["comparisons"], strict=True):
        if entry["dihedral"] != d:
            raise ValueError("Exchanged wing")
        ring = weights(finite, d, None)
        ideal = weights(infinite, d, "ideal")
        core = weights(infinite, d, "finite_core")
        ref = ideal(16, 384)
        growing = set()
        for label, end in ref.items():
            start = ideal(16, 96)[label]
            mid = ideal(16, 192)[label]
            ratio = entry["ideal_span_ratio"][label]
            check((mid - start) * ratio / abs(end), (end - mid) / abs(end))
            if ratio > 1:
                growing.add(label)
            elif not 0 < ratio < 1:
                raise ValueError("Nonmonotone or stationary strip")
            count += 1
        if growing != {"band_4", "band_17"}:
            raise ValueError("Different span trend")
        for name in ("extension", "core", "span", "chord", "sum"):
            row = next(q for q in entry["changes"] if q["source"] == name)
            values = []
            for label, b in ref.items():
                extension = max(abs(ring(16, n)[label] - core(16, n)[label]) for n in (192, 384))
                radius = max(abs(ideal(16, n)[label] - core(16, n)[label]) for n in (192, 384))
                chord = max(abs(ideal(16, n)[label] - ideal(32, n)[label]) for n in (96, 192))
                span = abs(ideal(16, 192)[label] - b)
                terms = {"extension": extension, "core": radius, "chord": chord, "span": span}
                value = sum(terms.values()) if name == "sum" else terms[name]
                check(row["relative"][label], value / abs(b))
                if label.startswith("band"):
                    values.append((value, b))
                count += 1
            if len(values) != 20:
                raise ValueError("Missing strips")
            check(row["band_max"], max(abs(v / b) for v, b in values))
            check(
                row["band_l2"] ** 2, sum(v * v for v, _ in values) / sum(b * b for _, b in values)
            )
            count += 2
    if count != 284:
        raise ValueError("Missing rows")
    return count, float(maximum)


if __name__ == "__main__":
    for d in (0, 5):
        for eps in (0.0, rings.CORE):
            print(d, eps, bounded(d, eps), infinite(d, eps))
    finite, ideal, report = [
        json.loads((rings.HERE / p).read_bytes(), parse_float=Q)
        for p in ("rings.json", "horseshoes.json", "comparison.json")
    ]
    print("Rational checks, maximum difference", audit(finite, ideal, report))
    report["comparisons"][0]["changes"][0]["relative"]["band_1"] += Q("1e-6")
    rejected(audit, finite, ideal, report)
