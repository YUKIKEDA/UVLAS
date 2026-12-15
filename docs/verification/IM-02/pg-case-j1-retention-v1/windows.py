"""Compare the same mixed shell on identical clocks at three wake retention lengths."""

import argparse
import json
import re
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = {1: "mixed-repeated-retirement", 2: "mixed-sliding-retirement", 3: "mixed-three-steps"}
CLOCK = (Q(5, 4), Q(5, 2), Q(15, 4))
GROUPS = ("position", "vertex", "circulation", "force", "moment")
MARKER = "UVLAS_WINDOW_V1"


def value(token):
    if re.fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", token) is None:
        raise ValueError("Not an exact rational")
    return Q(token)


def validate(profile, samples):
    if tuple(samples) != CLOCK:
        raise ValueError("Wrong clock")
    for i, rows in enumerate(samples.values(), 1):
        free = {identifier for kind, identifier, _ in rows if kind == "position"}
        if len(free) != 72 or not free.issubset(range(109)):
            raise ValueError("Wrong free chart")
        expected = {
            (kind, j, k)
            for kind, ids in (
                ("position", free),
                ("vertex", range(101, 109)),
                ("origin", [0]),
                ("force", [0]),
                ("moment", [0]),
            )
            for j in ids
            for k in range(3)
        }
        expected.update({("circulation", 200, 0), ("circulation", 202, 0)})
        if expected != set(rows) or expected != set(samples[CLOCK[0]]):
            raise ValueError("Missing or exchanged sample")
        for (kind, _, _), (_, radius, count) in rows.items():
            if count != 4 * min(profile, i):
                raise ValueError("Wrong retained count")
            if radius < 0 or (kind in ("position", "vertex", "circulation") and radius != 0):
                raise ValueError("Invalid output radius")


def parse(profile, text):
    marker = f"[.{TESTS[profile]}]"
    if "Filters: " + marker not in text or "Randomness seeded to: 19\n" not in text:
        raise ValueError("Wrong test or seed")
    if not re.search(r"All tests passed \([1-9][0-9]+ assertions in 1 test case\)", text):
        raise ValueError("Missing successful test completion")
    result = {}
    previous = Q(0)
    for line in text.splitlines():
        if not line.startswith(MARKER):
            continue
        tag, t, count, kind, identifier, axis, center, radius = line.split()
        time = value(t)
        if tag != MARKER or time < previous:
            raise ValueError("Changed record order")
        previous = time
        rows = result.setdefault(time, {})
        key = kind, int(identifier), int(axis)
        if key in rows:
            raise ValueError("Duplicate observation")
        rows[key] = value(center), value(radius), int(count)
    validate(profile, result)
    return result


def interval(a, b):
    center = abs(a[0] - b[0])
    radius = a[1] + b[1]
    return max(Q(0), center - radius), center + radius


def maxima(bounds):
    index = max(sorted(bounds), key=lambda i: bounds[i][1])
    return {
        "components": len(bounds),
        "maximum_lower": str(max(pair[0] for pair in bounds.values())),
        "maximum_upper": str(bounds[index][1]),
        "owner": index[1],
        "axis": index[2],
    }


def difference(a, b, identical):
    if a.keys() != b.keys():
        raise ValueError("Mismatched chart IDs")
    if identical and a != b:
        raise ValueError("History differs before retirement")
    for k in range(3):
        key = "origin", 0, k
        if a[key][:2] != b[key][:2]:
            raise ValueError("Different moment origins")
    # Until the first retired row the two outputs are the same stored numbers.
    # Do not combine their correlated radii as independent observations.
    return (
        {
            kind: maxima({key: interval(a[key], b[key]) for key in a if key[0] == kind})
            for kind in GROUPS
        }
        if not identical
        else {}
    )


def evaluate(data):
    rows = []
    for first, second in ((1, 3), (2, 3), (1, 2)):
        for step, time in enumerate(CLOCK, 1):
            groups = difference(data[first][time], data[second][time], step <= first)
            rows.append(
                {
                    "profiles": [first, second],
                    "seconds": str(time),
                    "identical_before_retirement": step <= first,
                    "bounds": groups,
                }
            )
    return rows


def sample_bytes(raw):
    # Catch prints an extra empty line after the success message.
    return raw[:-1] if raw.endswith(b"\n\n") else raw


def read_profiles(folder):
    data = {}
    inputs = {}
    for size in TESTS:
        text = (folder / f"window-{size}.txt").read_bytes()
        data[size] = parse(size, text.decode("utf-8"))
        inputs[str(size)] = sha256(sample_bytes(text)).hexdigest()
    return data, inputs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", nargs="?", type=Path, default=HERE)
    data, inputs = read_profiles(p.parse_args().folder)
    print(json.dumps({"inputs": inputs, "comparisons": evaluate(data)}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
