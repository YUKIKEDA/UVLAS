"""Audit the single structural skin Case independently of the compiled reader."""

import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path


def fraction(number):
    return Q(int(number["numerator"]), int(number["denominator"]))


def check(root):
    raw = (root / "wing.json").read_bytes()
    request = (root / "wing.si").read_bytes()
    case = json.loads(raw, parse_float=Q)
    si = json.loads(request)
    assert si["source_byte_count"] == len(raw)
    assert si["source_sha256"] == hashlib.sha256(raw).hexdigest()
    paths = {item["path"] for item in si["quantities"]}
    assert len(paths) == len(si["quantities"]) == 40856
    model = case["model"]
    assert case["analysis"]["physics"] == "structural"
    assert case["analysis"]["loads"][0]["acceleration"]["value"] == [0, 0, -Q("9.80665")]
    assert case["flow"]["kind"] == case["analysis"]["wake"]["kind"] == "none"
    assert model["aero_surfaces"] == []
    geometry = {item["id"]: item for item in model["geometry"]}
    shells = {int(item["id"]): item for item in model["shells"]}
    assert len(shells) == len(geometry) == 92
    (material,) = model["materials"]
    assert material["kind"] == "orthotropic3d"
    assert material["young"] == [135000000000, 10000000000, 10000000000]
    assert material["shear"] == [3800000000, 5000000000, 5000000000]
    assert material["poisson"] == [Q(".3"), Q(".3"), Q(".35")]
    assert material["density"] == 1600
    layers = set()
    for number in range(1, 93):
        patch = shells[number]
        pg = geometry[patch["geometry"]]
        assert pg["id"] == str(1000 + number)
        wing, ordinal = ("main", number - 1) if number <= 64 else ("tail", number - 65)
        row, col = divmod(ordinal, 4)
        old = json.loads((root / f"mass-{wing}-{row}-{col}.json").read_bytes(), parse_float=Q)
        prior = old["model"]["geometry"][0]
        for key, value in prior.items():
            if key not in ("id", "boundaries"):
                assert pg[key] == value
        for edge, previous in zip(pg["boundaries"], prior["boundaries"], strict=True):
            assert edge["vertices"] == previous["vertices"]
        for k, layer in enumerate(patch["layers"]):
            layers.add(layer["id"])
            assert layer["material"] == material["id"]
            assert [fraction(x) for x in layer["interval"]] == [Q(k, 4) - 1, Q(k + 1, 4) - 1]
            assert layer["axis"]["angle"]["value"] == [[0, 45, -45, 90, 90, -45, 45, 0][k]]
    assert len(layers) == 736
    roots = set()
    for support in model["supports"]:
        region = support["region"]
        host = int(region["target"]["id"])
        roots.add(host)
        assert region["geometry"] == shells[host]["geometry"]
        edge = geometry[region["geometry"]]["boundaries"][region["boundary"]]
        assert all(fraction(t) == 0 for _, t in edge["vertices"])
        assert support["components"] == [0, 1, 2]
    assert roots == {1, 2, 3, 4, 65, 66, 67, 68}
    for name, data in (("Case", raw), ("SI", request)):
        print(name, len(data), hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    check(Path(sys.argv[1]))
