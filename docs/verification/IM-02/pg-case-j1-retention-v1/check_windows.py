"""Check stored differences with integer endpoints and exercise attribution faults."""

import argparse
import json
from copy import deepcopy
from math import lcm
from pathlib import Path

import windows as w


def envelope(left, right):
    unit = lcm(*(q.denominator for q in [*left[:2], *right[:2]]))
    a, r, b, s = [q.numerator * (unit // q.denominator) for q in [*left[:2], *right[:2]]]
    points = [x - y for x in (a - r, a + r) for y in (b - s, b + s)]
    low = 0 if min(points) <= 0 <= max(points) else min(map(abs, points))
    return w.Q(low, unit), w.Q(max(map(abs, points)), unit)


def audit(data, results):
    same = checked = 0
    labels = set()
    for row in results:
        x, y = row["profiles"]
        t = w.Q(row["seconds"])
        labels.add((x, y, t))
        a, b = data[x][t], data[y][t]
        if t <= x * w.Q(5, 4):
            if a != b or row["bounds"] or not row["identical_before_retirement"]:
                raise ValueError("Changed history")
            same += len(a)
            continue
        if row["identical_before_retirement"]:
            raise ValueError("Retired material omitted")
        for group, record in row["bounds"].items():
            values = {k: envelope(v, b[k]) for k, v in a.items() if k[0] == group}
            if any(w.interval(a[k], b[k]) != bounds for k, bounds in values.items()):
                raise ValueError("Different interval endpoints")
            low = max(obs[0] for obs in values.values())
            high = max(obs[1] for obs in values.values())
            owner = (group, record["owner"], record["axis"])
            if (
                w.Q(record["maximum_lower"]) != low
                or w.Q(record["maximum_upper"]) != high
                or values[owner][1] != high
                or len(values) != record["components"]
            ):
                raise ValueError("Different independent maximum")
            checked += len(values)
    if len(labels) != 9 or same != 1004 or checked != 1240:
        raise ValueError("Missing profile, time or component")
    return same, checked


def reject(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise ValueError("Accepted changed sample")


def sample(n):
    lines = [f"Filters: [.{w.TESTS[n]}]", "Randomness seeded to: 19"]
    groups = {
        "position": range(72),
        "vertex": range(101, 109),
        "circulation": (200, 202),
        "force": (0,),
        "moment": (0,),
        "origin": (0,),
    }
    for i, t in enumerate(w.CLOCK, 1):
        count = 4 * min(n, i)
        for label, jobs in groups.items():
            for j in jobs:
                for k in range(1 if label == "circulation" else 3):
                    center = i + j + k + (0 if label == "origin" else count)
                    radius = "1/8" if label == "force" else "0"
                    lines.append(f"{w.MARKER} {t} {count} {label} {j} {k} {center} {radius}")
    return "\n".join([*lines, "All tests passed (753 assertions in 1 test case)", ""])


def controls():
    text = sample(1)
    values = {n: w.parse(n, sample(n)) for n in w.TESTS}
    answer = w.evaluate(values)
    audit(values, answer)
    if w.interval((w.Q(2), w.Q(5)), (w.Q(1), w.Q(2))) != (0, 8):
        raise ValueError("Zero crossing mishandled")
    reject(w.parse, 2, text)
    reject(w.parse, 1, text.replace("seeded to: 19", "seeded to: 23"))
    reject(w.parse, 1, text.replace("tests passed", "tests failed"))
    reject(w.parse, 1, text.replace("1/8", "-1/8"))
    reject(w.parse, 1, text.replace("position 0 0", "position 1 0"))
    reject(w.parse, 1, text.replace("circulation 202", "circulation 203"))
    reject(w.parse, 1, text.replace("15/4 4", "15/4 8"))
    reject(w.parse, 1, text.replace("5/2 4", "3/2 4"))
    bad = deepcopy(values)
    bad[2][w.Q(5, 2)]["position", 1, 0] = (w.Q(8), w.Q(0), 8)
    reject(w.evaluate, bad)
    bad = deepcopy(values)
    bad[1][w.Q(15, 4)]["origin", 0, 1] = (w.Q(7), w.Q(0), 4)
    reject(w.evaluate, bad)
    force = answer[-1]["bounds"]["force"]
    force["maximum_upper"] = force["maximum_lower"]
    reject(audit, values, answer)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("replay", nargs="?", type=Path)
    args = cli.parse_args()
    controls()
    body = json.loads((w.HERE / "comparison.json").read_bytes())
    data, inputs = w.read_profiles(w.HERE)
    if inputs != body["inputs"]:
        raise ValueError("Changed inputs")
    print("Identical components, endpoint checks:", audit(data, body["comparisons"]))
    if args.replay is not None:
        replay, digests = w.read_profiles(args.replay)
        if replay != data or w.evaluate(replay) != body["comparisons"]:
            raise ValueError("Different clock, point count, observation or interval")
        print("All sample values match. Output hashes match:", digests == inputs)
