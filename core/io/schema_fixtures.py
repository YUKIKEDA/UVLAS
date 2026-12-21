"""Adapt the independent R-05 oracle and normative examples for Catch2."""

import json
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


def bits(text):
    return int.from_bytes(struct.pack(">d", float.fromhex(text)), "big")


def prepare(output):
    root = Path(__file__).resolve().parents[2]
    output.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as scratch:
        fixtures = root / "tests/io/fixtures/r05-dead-traction-v1"
        reference = root / "docs/verification/IM-06/r05-si-requirements-v1/reference.py"
        subprocess.run([sys.executable, "-B", reference, fixtures, scratch], check=True)
        for route in ("parametric", "gmsh", "nastran"):
            directory = Path(scratch) / route
            (output / (route + ".json")).write_bytes((fixtures / route / "case.json").read_bytes())
            (output / (route + ".request")).write_bytes(
                (directory / "requirements.json").read_bytes()
            )

            def quantities(name, directory=directory):
                return json.loads((directory / name).read_bytes())["quantities"]

            with (output / (route + ".tsv")).open("w", encoding="ascii") as stream:
                for row, ref in zip(
                    quantities("catalog.json"), quantities("oracle.json"), strict=True
                ):
                    if row["path"] != ref["path"]:
                        raise ValueError(row)
                    print(
                        row["path"],
                        *row["dimension"],
                        ref["words"],
                        ref["q"],
                        bits(ref["high"]),
                        bits(ref["low"]),
                        file=stream,
                        sep="\t",
                    )
    for name, key in (("schema", "schema_examples"), ("initial-physical-state", "root_cases")):
        source = root / "docs/specs/foundation" / f"case-{name}-examples.json"
        for label, case in json.loads(source.read_bytes())[key].items():
            (output / (label + ".json")).write_bytes(
                json.dumps(case, separators=(",", ":")).encode()
            )

    # Purpose-built shape probe, not a physical reference solution.
    base = json.loads((output / "parametric.json").read_bytes())
    model = base["model"]
    frame = model["geometry"][0]["frame"]
    zero = [[0] * 6 for _ in range(6)]
    beam = {
        "id": "1",
        "nodes": [frame, frame],
        "coordinate": {"kind": "arclength", "length": 1},
        "section": {
            "kind": "matrix",
            "stiffness": zero,
            "line_density": 1,
            "center": [0] * 3,
            "inertia": [[0] * 3] * 3,
            "envelope": [1, 1],
            "warping": "free",
            "recovery": "unavailable",
            "source": "probe",
        },
        "initial_strain": [0] * 6,
        "residual_energy": 0,
        "viscosity": zero,
        "loads": [],
    }
    model["beams"] = [beam, {**beam, "id": "2"}]
    model["joints"] = [
        {
            "kind": "weld",
            "id": "1",
            "first": {"kind": "beam", "id": "1"},
            "second": {"kind": "beam", "id": "2"},
            "relative": frame,
            "first_end": "end",
            "second_end": "start",
        }
    ]
    base["numerics"]["scales"].append(
        {
            "kind": "explicit_layout",
            "field": "constraint",
            "targets": [],
            "layout": "f" * 64,
            "dimensions": [[1, 0, 0, 0], [0, 0, 0, 1]],
            "values": [1, 1],
        }
    )
    (output / "beam.json").write_bytes(json.dumps(base, separators=(",", ":")).encode())


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
