"""Run public validation and preparation on a folded Gmsh ribbon."""

import hashlib
import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path


def vertex(x, y):
    return [
        {"numerator": str(q.numerator), "denominator": str(q.denominator)}
        for q in (x, y)
    ]


def make_case(path, fixture, mesh):
    case = json.loads((fixture / "case.json").read_bytes())
    case["resources"]["maximum_memory_bytes"] = 1 << 40
    case["resources"]["maximum_wall_seconds"] = 300
    case["model"]["shells"][0]["loads"] = []
    for obs in case["observations"]:
        obs["comparison"]["reference"] = {"kind": "none"}
    sidecar = json.loads((fixture / "plate-gmsh.json").read_bytes())
    faces = []
    cuts = [0, Fraction(1, 2), Fraction(3, 4), 1]
    for index in range(3):
        left, right = cuts[index : index + 2]
        corners = [vertex(left, 0), vertex(right, 0), vertex(right, 1), vertex(left, 1)]
        faces.append(
            {
                "element": str(701 + index),
                "chart": {"orientation": "same", "vertices": corners},
            }
        )
    sidecar["shells"][0]["faces"] = faces
    for key, data in (("mesh", mesh), ("sidecar", json.dumps(sidecar).encode())):
        entry = case["model"]["geometry"][1][key]
        entry["sha256"] = hashlib.sha256(data).hexdigest()
        (path.parent / entry["path"]).write_bytes(data)
    path.write_text(json.dumps(case), encoding="utf-8")


def main(folder, cli, ext):
    sys.path.insert(0, ext)
    import _uvlas as uvlas

    fixture = Path("tests/io/fixtures/r05-dead-traction-v1/gmsh")
    for label in ("apart", "cross", "planar"):
        original = "apart" if label == "planar" else label
        lines = (folder / (original + ".msh")).read_text().splitlines()
        start = lines.index("1 2 3 4 5 6 7 8") + 1
        for i in range(8):
            x, y, z = map(int, lines[start + i].split())
            if label == "planar":
                x, z = (0, 4, 6, 8)[i // 2], 0
            lines[start + i] = f"{1000 + 250 * z} {2000 + 250 * x} {3000 + 1000 * y}"
        lines[lines.index("17 0 0 -1 4 2 2 1 7 0")] = (
            "17 750 2000 3000 1500 4000 5000 1 7 0"
        )
        mesh = ("\n".join(lines) + "\n").encode()
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "case.json"
            make_case(path, fixture, mesh)
            print(label, flush=True)
            subprocess.run([cli, "validate", path], check=True)
            reply = uvlas.load_case(path)
            if not reply.ok:
                raise ValueError(reply.diagnostic)
            del reply
            doc = json.loads(subprocess.check_output([cli, "si-catalog", path]))
            doc["schema"] = "uvlas.si-requirements/1"
            for row in doc["quantities"]:
                row.update(si_scale="1", absolute="1e-25", relative="1e-25")
            requirements = path.parent / "requirements.json"
            requirements.write_text(json.dumps(doc), encoding="utf-8")
            print(len(doc["quantities"]), flush=True)
            result = subprocess.run(
                [cli, "prepare", path, "--si-requirements", requirements], check=False
            )
            print("CLI prepare", result.returncode, flush=True)
            reply = uvlas.prepare(path, si_requirements=requirements)
            print(
                "Python prepare",
                reply.ok,
                None if reply.ok else reply.failure.code,
                reply.diagnostic,
                flush=True,
            )
            del reply


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
