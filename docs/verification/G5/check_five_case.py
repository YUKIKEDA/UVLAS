"""Audit the second PERF-FL-01 box and compare local ranks with integer elimination."""

import csv
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).parent


def exact(pair):
    return Q(int(pair["numerator"]), int(pair["denominator"]))


def shape(pg, n):
    main = n <= 80
    i, j = divmod(n - 1 if main else n - 81, 5)
    dy = Q(3, 40) if main else Q(1, 14)
    sweep = Q(float.fromhex("0x1.74b49cf3902d4p-2" if main else "0x1.665a8349d55e1p-4"))

    def chord(y):
        return Q(2, 5) - y / 6 if main else Q(4, 25) - Q(12, 125) * y

    def point(y, a):
        x = (0 if main else Q(6, 5)) + sweep * y + a
        z = y / 25 + a * (chord(y) - a) / 5 if main else Q(3, 20) + a * (chord(y) - a) / 10
        return x, y, z

    base = point(i * dy, chord(i * dy) * j / 5)
    assert pg["frame"]["rotation"] == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert pg["n"] == 2
    assert pg["thickness"]["values"] == [Q(1, 1000) if main else Q(3, 5000)] * 4
    domain = [[exact(v) for v in edge] for edge in pg["domain"]]
    assert domain == [[0, 0], [1, 0], [chord((i + 1) * dy) / chord(i * dy), 1], [0, 1]]
    result = Q(0)
    for t in (0, Q(1, 2), 1):
        y = (i + t) * dy
        for fraction in (0, Q(1, 2), 1):
            s = fraction * chord(y) / chord(i * dy)
            a = (j + fraction) * chord(y) / 5
            x = exact(pg["x0"]) + exact(pg["width"]) * s + exact(pg["skew"]) * t
            z = sum(
                exact(u["coefficient"]) * s ** u["powers"][0] * t ** u["powers"][1]
                for u in pg["coefficients"]
            )
            for ref, origin, x0, delta in zip(
                point(y, a), base, pg["frame"]["origin"], (x, t, z), strict=True
            ):
                assert ref == origin + dy * delta
                result = max(result, abs(ref - x0 - pg["reference_length"] * delta))
    assert result <= Q("2e-16")
    return result


def check(root):
    raw = (root / "box.json").read_bytes()
    data = json.loads(raw, parse_float=Q)["model"]
    si = json.loads((root / "box.si").read_bytes())
    assert si["source_byte_count"] == len(raw)
    assert si["source_sha256"] == hashlib.sha256(raw).hexdigest()
    assert len({x["path"] for x in si["quantities"]}) == len(si["quantities"]) == 52449
    assert len(data["beams"]) == 16 and len(data["joints"]) == 15
    assert len(data["geometry"]) == len(data["shells"]) == 115
    geometry = {p["id"]: p for p in data["geometry"]}
    shells = {int(p["id"]): p for p in data["shells"]}
    layers = set()
    errors = []
    for n in range(1, 116):
        shell = shells[n]
        pg = geometry[shell["geometry"]]
        assert pg["id"] == str(1000 + n)
        errors.append(shape(pg, n))
        for k, layer in enumerate(shell["layers"]):
            layers.add(layer["id"])
            assert layer["axis"]["angle"]["value"] == [[0, 45, -45, 90, 90, -45, 45, 0][k]]
            assert [exact(x) for x in layer["interval"]] == [Q(k, 4) - 1, Q(k + 1, 4) - 1]
    assert len(layers) == 920
    roots = set()
    for support in data["supports"]:
        region = support["region"]
        host = int(region["target"]["id"])
        roots.add(host)
        assert region["geometry"] == shells[host]["geometry"]
        edge = geometry[region["geometry"]]["boundaries"][region["boundary"]]
        assert all(exact(t) == 0 for _, t in edge["vertices"])
        assert support["components"] == [0, 1, 2]
    assert roots == {1, 2, 3, 4, 5, 81, 82, 83, 84, 85} and len(data["supports"]) == 10
    print(
        "main and tail coordinate differences (m)", float(max(errors[:80])), float(max(errors[80:]))
    )


def compare(source):
    expected = []
    for name in ["aircraft-five-rd/volume0.csv", "aircraft-second-rd/local1-0.csv"]:
        with (HERE / name).open() as file:
            for i, (slot, rank) in enumerate(csv.reader(file)):
                assert int(slot) == i
                expected.append(int(rank))
    rows = []
    for j in range(5):
        with (source / f"column{j}.log").open() as file:
            for row in csv.reader(file):
                if row and row[0] == "basis":
                    key, *values = map(int, row[1:])
                    assert (key - 1) % 5 == j
                    rows.append([key, *values])
    assert len(rows) == len(expected) == 115
    rows.sort()
    for i, (record, rank) in enumerate(zip(rows, expected, strict=True), 1):
        key, count, n, terms, actions = record
        assert key == i and n == rank and n <= count
        assert n <= terms <= n * count and 0 < actions <= 100000000000
    for label, items in (("main", rows[:80]), ("tail", rows[80:])):
        print(label, "rows, rank, terms, actions", *[sum(r[k] for r in items) for k in range(1, 5)])
    with (source / "five.csv").open("w") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
    if len(sys.argv) == 3:
        compare(Path(sys.argv[2]))
