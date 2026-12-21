"""Exercise the deployed command and (when built) extension on identical bytes."""

import gc
import hashlib
import json
import runpy
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

cli = Path(sys.argv[1])
inputs = Path(sys.argv[2])
binding = len(sys.argv) == 4
if binding:
    sys.path.insert(0, sys.argv[3])
    import uvlas


def command(*args):
    return subprocess.run([cli, *args], capture_output=True, check=False, timeout=60)


def reject(path, code):
    result = command("si-catalog", path)
    assert result.returncode == code, result
    assert not result.stdout
    assert result.stderr
    if binding:
        failed = uvlas.load_case(path)
        assert not failed.ok
        if code == 5:
            assert failed.failure.code == uvlas.FailureCode.ResourceExceeded
        try:
            _ = failed.value
        except ValueError:
            pass
        else:
            raise AssertionError("failure exposed a value")


provenance = command("--build-info")
assert provenance.returncode == 0, provenance
info = json.loads(provenance.stdout)
assert info["schema"] == "uvlas.build-info/1" and info["comparable"]
assert info["dependencies"]["eigen"] == "5.0.1"
assert (
    len(bytes.fromhex(info["source_sha256"])) == len(bytes.fromhex(info["settings_sha256"])) == 32
)
assert info["runtime"] and info["compiler"] and info["platform_key"]
assert len(info["commit"]) == 40 and isinstance(info["uncommitted_changes"], bool)
assert command("--build-info", "extra").returncode == 2
if binding:
    assert json.loads(uvlas.build_info().value) == info

root = Path(__file__).resolve().parents[2]
oracle = runpy.run_path(str(root / "docs/verification/IM-06/check-static-observation-example.py"))


def condition(raw):
    return oracle["condition"](oracle["read_json"](raw)).encode()


def replace_digest(raw, before, after):
    # R-05 declares only SHA-256. Keep the byte count and update every use.
    assert len(before) == len(after) and before != after
    old = hashlib.sha256(before).hexdigest().encode()
    assert old in raw
    return raw.replace(old, hashlib.sha256(after).hexdigest().encode())


def corruptions(route):
    yield "observations.json", b'"schema"', b'"schemX"'
    yield "observations.json", b'"observations":[{"id":"1"', b'"observations":[{"id":"9"'
    if route == "gmsh":
        yield "plate.msh", b"$EndElements", b"$EndElementX"
    elif route == "nastran":
        yield "plate.bdf", b"GRID,10,", b"GRID,1X,"
    if route != "parametric":
        yield f"plate-{route}.json", b'"schema"', b'"schemX"'
        yield f"plate-{route}.json", b'"element": "701"', b'"element": "702"'


def check_payloads(route, case, source, raw):
    # IO4-03/04, FD-09. An invalid binding must not be rejected merely
    # because changing a deck or sidecar invalidated the observation condition.
    failures = []
    observations = case.parent / "observations.json"
    original = observations.read_bytes()
    digest = condition(raw)
    assert digest in original
    for name, old, new in corruptions(route):
        path = case.parent / name
        before = (source / name).read_bytes()
        assert before.count(old) == 1
        after = before.replace(old, new)
        candidate = replace_digest(raw, before, after)
        path.write_bytes(after)
        if path != observations:
            updated = original.replace(digest, condition(candidate))
            observations.write_bytes(updated)
            candidate = replace_digest(candidate, original, updated)
        case.write_bytes(candidate)
        label = (route, name, new)
        result = command("si-catalog", case)
        if result.returncode != 2 or result.stdout or not result.stderr:
            failures.append((*label, "si-catalog", result.returncode, result.stderr))
        if binding:
            doc = json.loads(candidate, parse_float=Decimal)
            for method, response in (
                ("load_case", uvlas.load_case(case)),
                ("case_from_dict", uvlas.case_from_dict(doc, reference_root=case.parent)),
            ):
                if response.ok or response.failure.code != uvlas.FailureCode.InvalidInput:
                    failures.append(
                        (*label, method, "accepted" if response.ok else response.failure.code)
                    )
        path.write_bytes(before)
        observations.write_bytes(original)
    case.write_bytes(raw)
    return failures


with tempfile.TemporaryDirectory() as tmp:
    failures = []
    fixtures = root / "tests/io/fixtures/r05-dead-traction-v1"
    case = Path(tmp) / "翼 01.json"
    for route in ("parametric", "nastran", "gmsh", "whitespace"):
        raw = (inputs / f"{route}.json").read_bytes()
        expected = (inputs / f"{route}.catalog").read_bytes()
        source = fixtures / ("parametric" if route == "whitespace" else route)
        for file in source.iterdir():
            if file.name != "case.json":
                shutil.copyfile(file, Path(tmp) / file.name)
        case.write_bytes(raw)
        response = command("si-catalog", case)
        assert response.returncode == 0, response.stderr
        assert response.stdout == expected
        decoded = json.loads(expected)
        assert decoded["source_byte_count"] == len(raw)
        assert decoded["source_sha256"] == hashlib.sha256(raw).hexdigest()
        assert len(decoded["quantities"]) == (275 if route == "gmsh" else 273)
        if route != "whitespace":
            failures.extend(check_payloads(route, case, source, raw))
        if binding:
            document = json.loads(raw, parse_float=Decimal)
            assert not uvlas.case_from_dict(document).ok
            memory = uvlas.case_from_dict(document, reference_root=Path(tmp))
            assert memory.ok
            parent = uvlas.load_case(case)
            assert parent.ok
            model = parent.value
            del parent
            external = Path(tmp) / "observations.json"
            saved = external.read_bytes()
            external.write_bytes(bytes(len(saved)))
            reject(case, 2)
            assert not uvlas.case_from_dict(document, reference_root=Path(tmp)).ok
            assert uvlas.si_catalog(memory.value).ok
            external.write_bytes(saved)
            del memory
            case.write_bytes(b"{}")
            assert not uvlas.load_case(case).ok
            result = uvlas.si_catalog(case=model)
            assert result.ok
            owned = result.value
            assert isinstance(owned, bytes)
            assert uvlas.si_catalog(model).value == owned
            del result, model
            gc.collect()
            assert owned == expected
    assert command("si-catalog").returncode == 2
    assert command("si-catalog", case, case).returncode == 2
    reject(Path(tmp) / "missing.json", 2)
    case.write_bytes(b'{"schema":"uvlas.case/1","schema":"uvlas.case/1"}')
    reject(case, 2)
    limited = json.loads(raw)
    limited["resources"]["input"]["maximum_source_bytes"] = 1
    case.write_bytes(json.dumps(limited).encode())
    reject(case, 5)
    with case.open("wb") as stream:
        stream.truncate((8 << 20) + 1)
    reject(case, 5)
    assert not failures, failures
