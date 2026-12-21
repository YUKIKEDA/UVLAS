"""Make authenticated malformed payloads without weakening the source SHA checks."""

import hashlib
import json
import runpy
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests/io/fixtures/r05-dead-traction-v1"
DOCS = ROOT / "docs/verification/IM-06"


def encode(value):
    return json.dumps(value, separators=(",", ":")).encode()


def generate(out):
    helper = runpy.run_path(str(DOCS / "check-static-observation-example.py"))

    def inputs(route, file):
        path = DATA / route
        return json.loads((path / "case.json").read_bytes()), json.loads((path / file).read_bytes())

    def write(label, case, raw, route="parametric"):
        folder = out / label
        folder.mkdir(exist_ok=True, parents=True)
        if route == "parametric":
            for obs in case["observations"]:
                obs["comparison"]["reference"]["source"]["sha256"] = hashlib.sha256(raw).hexdigest()
            (folder / "observations.json").write_bytes(raw)
        else:
            g = case["model"]["geometry"][1]
            file = g["sidecar"]
            file["sha256"] = hashlib.sha256(raw).hexdigest()
            (folder / file["path"]).write_bytes(raw)
            for name in (g["mesh" if route == "gmsh" else "deck"]["path"], "observations.json"):
                (folder / name).write_bytes((DATA / route / name).read_bytes())
        (folder / "case.json").write_bytes(encode(case))

    for label in (
        "time",
        "side",
        "unit",
        "source",
        "duplicate",
        "unexpected",
        "unknown",
        "component",
        "negative",
        "basis",
        "new-version",
        "columns",
        "unsupported",
        "bounds",
    ):
        case, doc = inputs("parametric", "observations.json")
        doc["condition_sha256"] = helper["condition"](helper["read_json"](encode(case)))
        row = doc["observations"][0]
        item = row["components"][1]
        match label:
            case "time":
                row["comparison"]["time_s"] = 1
            case "side":
                row["observation"]["point"]["side"] = "lower"
            case "unit":
                item["unit"] = "mm"
            case "source":
                case["model"]["geometry"][0]["reference_length"] = 3
            case "duplicate":
                doc["observations"][1]["id"] = "01"
            case "unexpected":
                row["include"] = "payload"
            case "unknown":
                item["path"] = "payload"
            case "component":
                item["name"] = "x"
            case "negative":
                item["uncertainty"] = -1
            case "basis":
                row["observation"]["basis"]["kind"] = "local"
            case "new-version":
                doc = {"extra": True, "schema": "uvlas.observation-reference/2"}
            case "columns":
                case["observations"][0]["comparison"]["reference"]["columns"] = ["x", "x", "z"]
            case "unsupported":
                case["observations"][0]["quantity"] = "velocity"
            case "bounds":
                item["uncertainty"] = 1
        write(label, case, encode(doc))
    case, doc = inputs("parametric", "observations.json")
    reaction = case["observations"][1]
    reaction["comparison"]["reference"].update(columns=["Mz", "Fx"], uncertainty=[3, 4])
    case["units"].update(length="mm", time="ms")
    reaction["origin"] = [2000, 1000, 3000]
    for obs in case["observations"]:
        obs["comparison"]["window"] = [125, 125]
    for row in doc["observations"]:
        row["comparison"]["time_s"] = 0.125
        row["components"].reverse()
    doc["observations"][1]["components"] = [
        {"name": "Mz", "value": 2, "unit": "N*m", "uncertainty": 3},
        {"name": "Fx", "value": 1, "unit": "N", "uncertainty": 4000},
    ]
    doc["observations"].reverse()
    doc["condition_sha256"] = helper["condition"](helper["read_json"](encode(case)))
    write("subset", case, encode(doc))
    for label in (
        "layer",
        "thickness",
        "dimension",
        "orientation",
        "vertices",
        "chart",
        "other",
        "element",
        "extra",
        "mid",
        "component-order",
        "generator",
    ):
        route = "nastran" if label in {"mid", "component-order", "generator"} else "gmsh"
        case, doc = inputs(route, f"plate-{route}.json")
        row = doc["shells"][0]
        if route == "nastran":
            if label == "mid":
                doc["materials"][0]["material"] = "9"
            if label == "component-order":
                doc["supports"] = [{"set": "1", "grid": "2", "components": [2, 1], "support": "1"}]
            if label == "generator":
                doc["generator"] = ""
        else:
            face = row["faces"][0]
            match label:
                case "layer":
                    row["material_layers"][0]["material"] = "9"
                case "thickness":
                    row["full_thickness"] = "TOKEN"
                case "dimension":
                    row["physical"]["dimension"] = 1
                case "orientation":
                    face["chart"]["orientation"] = "unknown"
                case "vertices":
                    face["chart"]["vertices"].pop()
                    face["chart"]["vertices"].pop()
                case "chart":
                    face["chart"]["vertices"][0][0]["denominator"] = "0"
                case "other":
                    doc["geometry"] = "1"
                case "element":
                    row["faces"].append(face)
                case "extra":
                    face["chart"]["source"] = "bad"
        write(
            label, case, encode(doc).replace(b'"TOKEN"', b"2.54000000000000000000000000001"), route
        )


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
