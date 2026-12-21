"""Reauthenticate changed R-05 external data and the exact, unmodified SI rows."""

import copy
import json
import runpy
import sys
from hashlib import sha256
from pathlib import Path

base = Path(__file__).resolve().parents[2]
ref = base / "tests/io/fixtures/r05-dead-traction-v1"
oracle = runpy.run_path(str(base / "docs/verification/IM-06/check-static-observation-example.py"))
source, dest = map(Path, sys.argv[1:])


def digest(raw):
    return sha256(raw).hexdigest().encode()


def write(name, route, changes):
    output = dest / name
    output.mkdir(parents=True, exist_ok=True)
    folder = ref / route
    case = (folder / "case.json").read_bytes()
    for file in folder.iterdir():
        if file.name in {"case.json", "observations.json"}:
            continue
        before = file.read_bytes()
        after = changes.get(file.name, before)
        assert digest(before) in case
        case = case.replace(digest(before), digest(after))
        (output / file.name).write_bytes(after)
    before = (folder / "observations.json").read_bytes()
    condition = oracle["condition"](oracle["read_json"](case))
    after = before.replace(json.loads(before)["condition_sha256"].encode(), condition.encode())
    assert digest(before) in case
    case = case.replace(digest(before), digest(after))
    (output / "observations.json").write_bytes(after)
    (output / "case.json").write_bytes(case)
    request = json.loads((source / (route + ".request")).read_bytes())
    assert request["source_byte_count"] == len(case)
    request["source_sha256"] = digest(case).decode()
    (output / "case.si").write_bytes(json.dumps(request).encode())


mesh = (ref / "gmsh/plate.msh").read_bytes()
table = json.loads((ref / "gmsh/plate-gmsh.json").read_bytes())
deck = (ref / "nastran/plate.bdf").read_bytes()
for name, old, new in (
    ("deck-location", b"1000.0", b"1000.00000000000000001"),
    ("deck-thickness", b"2.54", b"2.54000000000000001"),
    ("deck-density", b"7.85D-9", b"7.86D-9"),
):
    write(name, "nastran", {"plate.bdf": deck.replace(old, new, 1)})

write(
    "warped",
    "gmsh",
    {
        "plate.msh": mesh.replace(
            b"1000 4000 5000\n1000 2000 5000", b"1000.0000000000001 4000 5000\n1000 2000 5000"
        )
    },
)
wrong = copy.deepcopy(table)
wrong["shells"][0]["faces"][0]["chart"]["orientation"] = "reversed"
write("orientation", "gmsh", {"plate-gmsh.json": json.dumps(wrong).encode()})
for name, tris in (
    ("two-triangles", [(0, 1, 2), (0, 2, 3)]),
    ("half", [(0, 1, 2)]),
    ("overlap", [(0, 1, 2), (0, 1, 3)]),
):
    side = copy.deepcopy(table)
    faces = side["shells"][0]["faces"]
    points = faces.pop()["chart"]["vertices"]
    elements = [f"1 {len(tris)} 701 {700 + len(tris)}", f"2 17 2 {len(tris)}"]
    for i, tri in enumerate(tris, start=701):
        ids = " ".join(str((10, 20, 40, 99)[j]) for j in tri)
        elements.append(f"{i} {ids}")
        chart = {"orientation": "same", "vertices": [points[j] for j in tri]}
        faces.append({"element": str(i), "chart": chart})
    data = mesh.split(b"$Elements")[0] + b"$Elements\n"
    data += "\n".join(elements).encode() + b"\n$EndElements\n"
    write(name, "gmsh", {"plate.msh": data, "plate-gmsh.json": json.dumps(side).encode()})
