"""Synthetic MSH tokens and authenticated single-fault file inputs for IO4-04."""

import copy
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "tests/io/fixtures/r05-dead-traction-v1/gmsh"

MESH = """$MeshFormat
4.1 0 4
$EndMeshFormat
$PhysicalNames
2
2 7 "not the lookup key"
1 7 "edge"
$EndPhysicalNames
$Entities
2 1 1 0
2 1.0 0 0 0
1 0 0 0 1 4
8 0 0 0 1 0 0 1 7 2 -1 2
17 0 0 0 1 1 0 1 7 1 -8
$EndEntities
$Nodes
2 3 10 18446744073709551615
2 17 0 0
2 17 1 3
40 10 18446744073709551615
1.0 1 1e-500 +.250 1.
0 0 0 0 0
1 0 0 1 0
$EndNodes
$Nodes
1 1 99 99
2 17 0 1
99
0 1 0
$EndNodes
$Elements
4 3 1 701
2 17 2 0
0 1 15 1
1 10
1 8 1 1
2 10 18446744073709551615
2 17 2 1
701 10 18446744073709551615 40
$EndElements
$Elements
1 1 702 702
2 17 2 1
702 10 40 99
$EndElements
"""


def generate(output):
    source = json.loads((ROOT / "case.json").read_bytes())
    side = json.loads((ROOT / "plate-gmsh.json").read_bytes())
    row = side["shells"][0]
    face = row["faces"][0]["chart"]
    other = copy.deepcopy(row)
    other["faces"][0]["element"] = "702"
    other["faces"][0]["chart"]["vertices"].pop(1)
    face["vertices"].pop()
    side["shells"] = [other, row]
    side["supports"] = [{"physical": {"dimension": 1, "tag": 7}, "support": "1"}]

    def write(label, mesh, table=side):
        dest = output / label
        dest.mkdir(exist_ok=True, parents=True)
        case = copy.deepcopy(source)
        for key, raw in (("mesh", mesh.encode()), ("sidecar", json.dumps(table).encode())):
            ref = case["model"]["geometry"][1][key]
            ref["sha256"] = hashlib.sha256(raw).hexdigest()
            (dest / ref["path"]).write_bytes(raw)
        (dest / "observations.json").write_bytes((ROOT / "observations.json").read_bytes())
        (dest / "case.json").write_bytes(json.dumps(case).encode())

    write("split", MESH)
    imperial = copy.deepcopy(side)
    imperial["length"] = "in"
    for shell in imperial["shells"]:
        shell["full_thickness"] = 0.1  # 2.54 mm
        chart = shell["faces"][0]["chart"]
        for vertex in chart["vertices"]:
            vertex.reverse()
        chart["orientation"] = "reversed"
    write("inches", MESH.replace("1.0 1 1e-500", "+.250 -002. 001E+1"), imperial)
    write("same-mesh", MESH, imperial)
    budget = {"distance_budget": 1e-6, "normal_budget": 1e-4, "conversion_observations": ["1"]}
    write("double-budget", MESH, {**side, "conversion": budget})
    for label in ("budget", "zero-distance", "missing-observation", "nested-reference"):
        conversion = copy.deepcopy(budget)
        if label == "zero-distance":
            conversion["distance_budget"] = 0
        if label == "missing-observation":
            conversion["conversion_observations"] = ["300"]
        if label == "nested-reference":
            conversion["include"] = "bad"
        write(label, MESH, {**side, "conversion": conversion})
        path = output / label / "case.json"
        case = json.loads(path.read_bytes())
        content = b"geometry syntax is checked separately"
        (path.parent / "geometry.ref").write_bytes(content)
        case["model"]["geometry"][1]["reference"] = {
            "kind": "supplied",
            "file": {
                "source_id": "90",
                "path": "geometry.ref",
                "role": "reference-geometry",
                "sha256": hashlib.sha256(content).hexdigest(),
            },
        }
        path.write_bytes(json.dumps(case).encode())
    raw = (ROOT / "plate.msh").read_text(encoding="ascii")
    write("bare", raw[: raw.index("$Entities")] + raw[raw.index("$Nodes") :])
    for label, old, new in [
        ("binary", "4.1 0 4", "4.1 1 4"),
        ("version", "4.1 0 4", "4.0 0 8"),
        ("width", "4.1 0 4", "4.1 0 2"),
        ("ghost", "$PhysicalNames", "$GhostElements"),
        ("high-order", "2 17 2 1", "2 17 9 1"),
        ("volume", "2 17 2 1", "3 17 4 1"),
        ("lexeme", "1e-500", "1e-"),
        ("nan", "+.250", "nan"),
        ("min", "2 3 10 1844", "2 3 11 1844"),
        ("max", "4 3 1 701", "4 3 1 702"),
        ("count", "4 3 1 701", "4 4 1 701"),
        ("node", "702 10 40 99", "702 10 46 99"),
        ("zero", "701 10", "701 0"),
        ("duplicate", "40 10 1844", "10 10 1844"),
        ("repeated", "1 1 99 99\n2 17 0 1\n99", "1 1 40 40\n2 17 0 1\n40"),
        ("element-duplicate", "1 1 702 702\n2 17 2 1\n702", "1 1 701 701\n2 17 2 1\n701"),
        ("dimension", "2 17 2 1", "1 8 2 1"),
        ("empty-node", "2 17 0 0", "2 99 0 0"),
        ("empty-element", "2 17 2 0", "2 99 2 0"),
        ("orientation", "1 -8", "1 -9"),
        ("boundary-range", "1 -8", "1 -2147483648"),
        ("physical-range", '2 7 "', '2 2147483648 "'),
        ("entity-range", "17 0 0 0", "2147483648 0 0 0"),
        ("membership", "1 7 1 -8", "1 2147483648 1 -8"),
        ("block-tag", "2 17 0 0", "2 2147483648 0 0"),
        ("max-tag", "18446744073709551615", "18446744073709551616"),
        ("wrong-group", "1 7 1 -8", "1 77 1 -8"),
        ("missing-support", "1 7 2 -1", "1 9 2 -1"),
        ("unattached", "2 10 18446744073709551615", "2 99 18446744073709551615"),
    ]:
        if old not in MESH:
            raise ValueError(label)
        write(label, MESH.replace(old, new, 1))
    write("empty", MESH, {**side, "shells": [], "supports": []})
    for label in ("omission", "undeclared", "arity"):
        variant = copy.deepcopy(side)
        target = variant["shells"][0]["faces"][0]
        if label == "omission":
            # Remove 702. Element 701 and the support edge must still match,
            # so no unrelated contact failure can mask incomplete coverage.
            variant["shells"].pop(0)
        elif label == "undeclared":
            target["element"] = "808"
        else:
            target["chart"]["vertices"].append(face["vertices"][0])
        write(label, MESH, variant)

    # The same optional conversion record applies to Nastran sidecars.
    nastran = ROOT.parent / "nastran"
    dest = output / "nastran"
    dest.mkdir(exist_ok=True, parents=True)
    case = json.loads((nastran / "case.json").read_bytes())
    ext = case["model"]["geometry"][1]
    for name in ("observations.json", ext["deck"]["path"]):
        (dest / name).write_bytes((nastran / name).read_bytes())
    original = json.loads((nastran / ext["sidecar"]["path"]).read_bytes())
    raw = json.dumps({**original, "conversion": budget}).encode()
    (dest / ext["sidecar"]["path"]).write_bytes(raw)
    ext["sidecar"]["sha256"] = hashlib.sha256(raw).hexdigest()
    (dest / "case.json").write_bytes(json.dumps(case).encode())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
