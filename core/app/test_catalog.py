"""Exercise the deployed command and (when built) extension on identical bytes."""

import gc
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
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


with tempfile.TemporaryDirectory() as tmp:
    fixtures = Path(__file__).resolve().parents[2] / "tests/io/fixtures/r05-dead-traction-v1"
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
        if binding:
            document = json.loads(raw)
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
