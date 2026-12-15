import hashlib, json, re
from fractions import Fraction as Q
from pathlib import Path

root = Path("tests/io/fixtures/nastran-weld-v1")


def q(x):
    return Q(re.sub(r"(?<=\d)([+-]\d+)$", r"e\1", x) or "0")


case = json.loads((root / "case.json").read_bytes(), parse_float=Q)
model = case["model"]
deck = {}
for line in (root / "chain.bdf").read_text().splitlines():
    card, k, *fields = line.split(",")
    deck[card, k] = fields
lookup = json.loads((root / "chain.json").read_bytes())
assert lookup["geometry"] == "3"


def diag(values):
    return [[v if i == j else 0 for j in range(len(values))] for i, v in enumerate(values)]


beams = {r["id"]: r for r in model["beams"]}
assert len(lookup["beams"]) == len(beams) == 4
for row in lookup["beams"]:
    k = row["element"]
    b = beams[row["beam"]]
    pid, u, v, *axis = deck["CBEAM", k]
    mid, *prop = deck["PBEAM", pid]
    area, i1, i2, i12, j = map(q, prop)
    E, G, nu, rho = map(q, deck["MAT1", mid])
    assert E == 2 * G * (1 + nu) and i12 == 0
    assert list(map(q, axis)) == [0, 1, 0]
    for index, grid in enumerate((u, v)):
        p = list(map(q, deck["GRID", grid][1:]))
        assert b["nodes"][index] == dict(origin=p, rotation=diag([1, 1, 1]))
    length = b["nodes"][1]["origin"][0] - b["nodes"][0]["origin"][0]
    assert length == b["coordinate"]["length"] == Q(1, 4)
    s = b["section"]
    assert s["line_density"] == rho * area
    assert s["inertia"] == diag([rho * (i1 + i2), rho * i1, rho * i2])
    assert s["stiffness"] == diag([E * area, G * area, G * area, G * j, E * i1, E * i2])
    print(k, b["id"], pid, mid, u, v, "OK")
for n, w in enumerate(model["joints"], 1):
    assert (w["first"]["id"], w["first_end"], w["second"]["id"], w["second_end"]) == (
        str(n),
        "end",
        str(n + 1),
        "start",
    )
    assert w["relative"] == dict(origin=[0, 0, 0], rotation=diag([1, 1, 1]))
    assert beams[str(n)]["nodes"][-1] == beams[str(n + 1)]["nodes"][0]
for name in ["case.json", "chain.bdf", "chain.json"]:
    print(name, hashlib.sha256((root / name).read_bytes()).hexdigest())
