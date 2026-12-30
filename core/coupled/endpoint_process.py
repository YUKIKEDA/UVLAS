"""Compare the complete second endpoint after a fresh-process restart."""

import copy
import hashlib
import json
import math
import struct
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory


def word(n: int) -> bytes:
    return struct.pack("<Q", n)


def frame(data: bytes) -> bytes:
    return word(len(data)) + data


def rational(n: int, d: int = 1) -> bytes:
    return frame(str(n).encode("ascii")) + frame(str(d).encode("ascii"))


def fingerprint(group: bytes, key: bytes, value: bytes) -> str:
    record = hashlib.sha256(key + value).digest()
    prefix = (
        frame(b"uvlas.checkpoint.fingerprint")
        + frame(group)
        + word(4 if group == b"version" else 1)
        + word(1)
    )
    return hashlib.sha256(prefix + frame(key) + frame(record)).hexdigest()


def verify_fingerprints(ids: dict[str, str], inherited: bool) -> None:
    # Plate 87, layer 7, density 3, E = 12 = (3/4)*2**4, nu = 0.
    material = word(87) + word(7) + rational(-1) + rational(1) + rational(3)
    material += word(4) + rational(3, 4) + word(0) + rational(0)
    if ids["material"] != fingerprint(b"material", b"j1-isotropic-v1", material):
        raise RuntimeError("incorrect J1 material fingerprint")
    algorithm = rational(1, 2) + struct.pack("<ddQ", 0.5, 0.0, 0)
    algorithm += (word(0) + word(10000)) * 3
    algorithm += struct.pack("<QQQQdd", 32, 128, 6, 8, 1e-8, 0.1)
    algorithm += rational(0) * 2 + rational(*(1e-8).as_integer_ratio()) + rational(0)
    if ids["algorithm"] != fingerprint(b"algorithm", b"j1-bdf2-v1", algorithm):
        raise RuntimeError("incorrect J1 algorithm fingerprint")
    versions = (
        b"uvlas.checkpoint/1",
        b"PG-BDF2/1",
        b"UVWAKE1/2" if inherited else b"UVWAKE1/1",
        b"J1-MATL/1" if inherited else b"J1-INIT/1",
        b"J1-ENDP/2" if inherited else b"J1-ENDP/1",
        b"j1-output/1",
        b"j1-stencil/1",
        b"resume-budget-v1",
        b"execution_binding_v1",
        b"execution_environment_v1",
    )
    payload = b"".join(frame(v) for v in versions)
    if ids["version"] != fingerprint(b"version", b"j1-endpoint-v4", payload):
        raise RuntimeError("incorrect J1 codec fingerprint")


def stencil(path: Path, epoch: int, inherited: bool) -> bytes:
    def read(name: str) -> bytes:
        return (path / f"chunk-stencil_{name}.bin").read_bytes()

    table = [v for (v,) in struct.iter_unpack("<Q", read("layout"))]
    lengths, offsets = table[1:8], table[8:]
    if table[0] != 1 or not offsets or offsets != sorted(set(offsets)):
        raise RuntimeError("invalid stencil layout")
    hi, lo = read("hi"), read("lo")
    if len(hi) != len(lo) or len(hi) != len(offsets) * 8:
        raise RuntimeError("incomplete two-word history")
    parts = sorted(path.glob("chunk-stencil_[0-6]_*.bin"))
    result = bytearray()
    pair = 0
    for file, size in zip(parts, lengths, strict=True):
        raw = file.read_bytes()
        end = len(result) + size
        cursor = 0
        while pair < len(offsets) and offsets[pair] < end:
            count = offsets[pair] - len(result)
            if count < 0:
                raise RuntimeError("overlapping pair")
            result.extend(raw[cursor : cursor + count])
            cursor += count
            index = slice(8 * pair, 8 * (pair + 1))
            result.extend(hi[index] + lo[index])
            pair += 1
        count = end - len(result)
        result.extend(raw[cursor : cursor + count])
        pad = raw[cursor + count :]
        if len(result) != end or len(pad) >= 8 or any(pad):
            raise RuntimeError("incorrect block length")
    if pair != len(offsets) or hashlib.sha256(result[:-32]).digest() != result[-32:]:
        raise RuntimeError("incorrect endpoint reconstruction")
    codec = 0x554A31454E445002 if inherited else 0x554A31454E445001
    if struct.unpack_from("<QQ", result) != (codec, epoch):
        raise RuntimeError("incorrect first epoch")
    if struct.unpack_from("<dd", hi, 8) != (-2.0, 0.125 * epoch):
        raise RuntimeError("incorrect forcing")
    return bytes(result)


def verify_outputs(path: Path, inherited: bool) -> None:
    manifest = json.loads((path / "manifest.json").read_bytes())
    verify_fingerprints(manifest["fingerprints"], inherited)
    names = [c["name"] for c in manifest["chunks"]]
    if names != sorted(set(names)) or len(names) != 118:
        raise RuntimeError("unexpected output table")
    if {f"chunk-{n}.bin" for n in names} != {p.name for p in path.glob("chunk-*")}:
        raise RuntimeError("chunk set mismatch")
    for c in manifest["chunks"]:
        payload = (path / f"chunk-{c['name']}.bin").read_bytes()
        if len(payload) != c["bytes"] or len(payload) != math.prod(c["shape"]) * 8:
            raise RuntimeError("shape or length mismatch")
        if hashlib.sha256(payload).hexdigest() != c["sha256"]:
            raise RuntimeError("incorrect chunk hash")
    if struct.unpack("<Q", (path / "chunk-j1_quality_recovered.bin").read_bytes()) != (1,):
        raise RuntimeError("missing discrete recovery quality")
    raw = (path / "chunk-execution_environment_v1.bin").read_bytes()
    revision, length = struct.unpack_from("<QQ", raw)
    if revision != 1 or len(raw) != 16 + length + (-length % 8) or any(raw[16 + length :]):
        raise RuntimeError("invalid environment framing")
    env = json.loads(raw[16 : 16 + length])
    if (
        env["schema"] != "uvlas.build-info/1"
        or not env["comparable"]
        or not env["runtime"]
        or env["workers"] != 1
        or env["mxcsr_control"] != 0x1F80
    ):
        raise RuntimeError("invalid environment")
    record = (path / "chunk-resume-budget-v1.bin").read_bytes()
    ns, used, count, iterations = struct.unpack("<4Q", record)
    digest = (path / "chunk-execution_binding_v1.bin").read_bytes()
    if (ns, count, iterations) != (3600000000000, 20, 19):
        raise RuntimeError("incorrect execution limits")
    if not 6000000000 <= used < ns:
        raise RuntimeError("incorrect execution budget")
    if digest != hashlib.sha256(stencil(path, 1, inherited) + record).digest():
        raise RuntimeError("budget refers to a different endpoint")
    for word in ("hi", "lo"):
        data = (path / f"chunk-j1_dh_gamma_m2_s2_{word}.bin").read_bytes()
        if not math.isfinite(struct.unpack("<d", data)[0]):
            raise RuntimeError("invalid circulation derivative")


def restart_cases(path: Path, declaration: bytes | None) -> None:
    # The fixture exercises Case selection and SI resource policy. The physical
    # two-step trial remains a separately prepared input in endpoint_history.
    doc = json.loads(Path(sys.argv[3]).read_bytes())

    def write(name: str) -> None:
        case = path / (name + ".json")
        case.write_text(json.dumps(doc), encoding="utf-8")
        catalog = json.loads(subprocess.check_output([sys.argv[2], "si-catalog", case]))
        catalog["schema"] = "uvlas.si-requirements/1"
        for row in catalog["quantities"]:
            row.update(si_scale="1", absolute="1e-15", relative="1e-15")
        if name == "zero-width":
            selected = next(
                row
                for row in catalog["quantities"]
                if row["path"] == "/initial/perturbation/shells/0/displacement/r/terms/0/value/2"
            )
            selected.update(absolute="0", relative="0")
        if name == "restart":
            catalog["quantities"].reverse()
            for row in catalog["quantities"]:
                row["si_scale"] = {"numerator": "3", "denominator": "3"}
                row["relative"] = "0.0000000000000010"
        if name in ("si_scale", "absolute", "relative"):
            catalog["quantities"][0][name] = "2" if name == "si_scale" else "2e-15"
        (path / (name + ".si")).write_text(json.dumps(catalog), encoding="utf-8")

    if declaration is None:
        doc["resources"]["maximum_wall_seconds"] = 3600
        doc["resources"]["maximum_total_iterations"] = 20
        write("original")
        doc["initial"] = json.loads(
            Path(sys.argv[3]).with_name("coupled_transient_nonzero.json").read_bytes()
        )["initial"]
        write("nonzero")
        write("zero-width")
        doc["units"].update(length="mm", time="ms")
        write("initial-units")
        doc["units"].update(length="m", time="s")
        change = doc["initial"]["perturbation"]
        displacement = change["displacements"][0]
        speed = change["velocities"][0]
        displacement["tolerance"][2] = 0
        write("initial-exact")
        displacement["tolerance"][2] = 1e-12
        displacement["value"][2] = 0.010000000001
        write("initial-within")
        displacement["value"][2] = 0.01000000000101
        write("initial-outside")
        displacement["value"][2] = 0.01
        change["displacements"].append(displacement)
        write("initial-duplicate-point")
        change["displacements"].pop()
        displacement["point"]["side_s"] = "upper"
        write("initial-wrong-side")
        displacement["point"]["side_s"] = "lower"
        speed["tolerance"][2] = -1e-12
        write("initial-negative")
        speed["tolerance"][2] = 1e-12
        speed["value"][2] = 0.01
        write("initial-wrong-speed")
        speed["value"][2] = 0.02
        shell = doc["initial"]["perturbation"]["shells"][0]
        shells = doc["initial"]["perturbation"]["shells"]
        shells.insert(
            0, {"shell": "2", "displacement": shell["velocity"], "velocity": shell["displacement"]}
        )
        model = doc["model"]
        second = copy.deepcopy(model["shells"][0])
        second.update(id="2", geometry="2")
        second["layers"][0]["id"] = "2"
        model["geometry"].append(dict(model["geometry"][0], id="2"))
        model["shells"].append(second)
        write("initial-reversed")
        shells[0]["shell"] = "1"
        write("initial-duplicate")
        model["geometry"].pop()
        model["shells"].pop()
        shells.pop(0)
        shell["displacement"] = {
            "kind": "half_cells",
            "cells": [
                {
                    "cell": [s, t],
                    "r": {
                        "terms": [
                            {
                                "powers": [k, 0],
                                "value": [0, 0, {"numerator": str(v), "denominator": "1600"}],
                            }
                            for k, v in enumerate(((2 * s + 1) ** 2, 2 * (2 * s + 1), 1))
                        ]
                    },
                    "p": {"terms": []},
                    "c": {"terms": []},
                }
                for s in range(2)
                for t in range(2)
            ],
        }
        write("initial-cells")
        shell["displacement"]["cells"].pop()
        write("initial-missing")
        return
    del doc["initial"]
    doc["restart"] = {
        "directory": "checkpoint-1",
        "manifest_sha256": declaration.hex(),
        "compatibility": "same_environment_bitwise",
        "budget": [],
    }

    doc["resources"]["maximum_wall_seconds"] = 1800.1250000009
    doc["resources"]["maximum_total_iterations"] = 21
    write("restart")
    for name in ("si_scale", "absolute", "relative"):
        write(name)
    doc["resources"]["maximum_total_iterations"] = 18
    write("limited")
    doc["resources"]["maximum_total_iterations"] = 21
    doc["resources"]["maximum_wall_seconds"] = 6
    write("expired")
    doc["resources"]["maximum_wall_seconds"] = 1800
    doc["restart"]["compatibility"] = "qualified_cross_environment"
    doc["restart"]["budget"] = [obs["budget"] for obs in doc["observations"]]
    write("cross")


def main() -> None:
    binary = Path(sys.argv[1]).resolve(strict=True)
    if sys.argv[4:] not in ([], ["material"]):
        raise ValueError("unknown J1 checkpoint mode")
    inherited = sys.argv[4:] == ["material"]
    writer = "Write inherited J1 images" if inherited else "Write continuous J1 images"
    reader = (
        "Resume inherited J1 from the first image"
        if inherited
        else "Resume J1 from the first image"
    )
    with TemporaryDirectory(prefix="uvlas-j1-") as folder:
        path = Path(folder)
        restart_cases(path, None)
        subprocess.run([binary, writer], cwd=path, check=True)
        checkpoint = path / "checkpoint-1"
        verify_outputs(checkpoint, inherited)
        rows = json.loads((path / "original.si").read_bytes())["quantities"]
        reference = bytearray(word(len(rows)))
        for row in sorted(rows, key=lambda entry: entry["path"].encode()):
            reference.extend(frame(row["path"].encode()))
            reference.extend(struct.pack("<4h", *row["dimension"]))
            for key in ("si_scale", "absolute", "relative"):
                value = Fraction(row[key])
                reference.extend(rational(value.numerator, value.denominator))
        if len(rows) != 279 or reference != (path / "conditions.bin").read_bytes():
            raise RuntimeError("incorrect SI checkpoint table")
        if sorted(path.glob(".uvlas-stage-*")):
            raise RuntimeError("uncommitted directory leaked")
        declaration = hashlib.sha256((checkpoint / "manifest.json").read_bytes()).digest()
        (path / "declared.bin").write_bytes(declaration)
        (path / "moved").mkdir()
        (path / "checkpoint-3").rename(path / "moved" / "checkpoint-3")
        restart_cases(path, declaration)
        subprocess.run([binary, reader], cwd=path, check=True)
        expected = (path / "continuous.bin").read_bytes()
        if (
            json.loads((checkpoint / "manifest.json").read_bytes())["fingerprints"]
            != json.loads((path / "checkpoint-2" / "manifest.json").read_bytes())["fingerprints"]
        ):
            raise RuntimeError("equivalent SI conditions changed the fingerprints")
        first = (checkpoint / "chunk-resume-budget-v1.bin").read_bytes()
        second = (path / "checkpoint-2" / "chunk-resume-budget-v1.bin").read_bytes()
        ns, used, count, iterations = struct.unpack("<4Q", second)
        if (ns, count, iterations) != (1800125000000, 20, 19) or not struct.unpack("<4Q", first)[
            1
        ] < used < ns:
            raise RuntimeError("the second checkpoint lost the tighter Case limit or elapsed time")
        if (
            path / "checkpoint-2" / "chunk-execution_binding_v1.bin"
        ).read_bytes() != hashlib.sha256(expected + second).digest():
            raise RuntimeError("second budget does not belong to the continuous endpoint")
        if stencil(path / "checkpoint-2", 2, inherited) != expected:
            raise RuntimeError("second checkpoint differs from continuous execution")
        if not expected or expected != (path / "resumed.bin").read_bytes():
            raise RuntimeError("J1 endpoint changed across processes")


if __name__ == "__main__":
    main()
