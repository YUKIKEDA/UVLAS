"""Adapt the independent R-05 oracle and normative examples for Catch2."""

import hashlib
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
            catalog = (directory / "catalog.json").read_bytes()
            (output / (route + ".catalog")).write_bytes(catalog)
            if route == "parametric":
                raw = b" \n" + (fixtures / route / "case.json").read_bytes() + b"\r\n"
                shifted = json.loads(catalog)
                shifted["source_byte_count"] = len(raw)
                shifted["source_sha256"] = hashlib.sha256(raw).hexdigest()
                (output / "whitespace.json").write_bytes(raw)
                (output / "whitespace.catalog").write_bytes(
                    json.dumps(shifted, separators=(",", ":")).encode()
                )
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


def prepare_sources(output):
    case = json.loads((output / "coupled_transient.json").read_bytes())

    def ref(i, role):
        return {
            "source_id": str(i),
            "role": role,
            "path": f"{i}.ref",
            "sha256": hashlib.sha256(b"abc").hexdigest(),
        }

    # Deliberately put initial first and sidecar before deck and mesh.
    geometry = case["model"]["geometry"]
    geometry.extend(
        [
            {
                "id": "2",
                "kind": "nastran",
                "sidecar": ref(2, "nastran-sidecar"),
                "deck": ref(1, "nastran-deck"),
                "dialect": "msc-2022.1",
                "mode": "structural-extraction",
                "excluded_cards": [],
            },
            {
                "id": "3",
                "kind": "gmsh",
                "reference": {"kind": "supplied", "file": ref(5, "reference-geometry")},
                "sidecar": ref(4, "gmsh-sidecar"),
                "mesh": ref(3, "gmsh-msh4.1-ascii"),
            },
        ]
    )
    case["analysis"]["branch"]["seed"] = {
        "kind": "prepared",
        "history": ref(6, "preparation-history"),
    }
    obs = case["observations"][0]
    obs["comparison"]["reference"] = {
        "kind": "file",
        "source": ref(7, "observation-reference"),
        "columns": ["x", "y", "z"],
        "uncertainty": [0] * 3,
    }
    case["observations"].append({**obs, "id": "909"})
    case.pop("initial")
    manifest = {"initial": {"kind": "prepared_history", "file": ref(8, "initial-history")}, **case}
    (output / "sources.json").write_bytes(json.dumps(manifest, separators=(",", ":")).encode())


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
    prepare_sources(Path(sys.argv[1]))
