"""IO4-02, FD-08, FD-11, V-USE: verify owned input and output roots in an installed wheel."""

import csv
import hashlib
import json
import runpy
import subprocess
import sys
from contextlib import chdir
from decimal import Decimal
from pathlib import Path

import _uvlas

HELPERS = runpy.run_path(str(Path(__file__).with_name("check-wheel-static-observations.py")))


def verify(cli, work):
    fixture = HELPERS["fixture_functions"](cli)
    work.mkdir()
    root = work / "source"
    root.mkdir()
    (root / "nested").mkdir()
    case = fixture["flat_input"](1)
    case["output"]["directory"] = "nested/report"
    reference = fixture["zero_displacement_reference"](case)
    (root / "observations.json").write_bytes(reference)
    document = json.loads(fixture["encode"](case), parse_float=Decimal)
    acquired = _uvlas.case_from_dict(document, reference_root=root)
    assert acquired.ok, acquired.diagnostic
    owner = acquired.value
    document.clear()
    requests = fixture["encode"](fixture["owned_requests"](owner))
    (work / "requirements.json").write_bytes(requests)
    # Only the retained directory still names the destination. The original
    # spelling and the working directory both point at empty alternatives.
    moved = root.rename(work / "moved")
    (root / "nested").mkdir(parents=True)
    (work / "nested").mkdir()
    (moved / "observations.json").write_bytes(b"invalid")
    output = moved / "nested/report"
    with chdir(work):
        reply = _uvlas.run(owner, si_requirements="requirements.json")
    assert reply.ok, reply.diagnostic
    assert not any((root / "nested").iterdir())
    assert not any((work / "nested").iterdir())
    assert (work / "requirements.json").read_bytes() == requests
    status = (output / "status.json").read_bytes()
    assert reply.value == status and json.loads(status)["completed"]
    assert json.loads(status)["failure"] is None
    resolved = json.loads((output / "resolved-case.json").read_bytes())
    original = resolved["original_case_utf8"].encode()
    assert hashlib.sha256(original).digest() == owner.source_sha256
    assert json.loads(original) == case
    detached = output.rename(work / "detached")
    assert _uvlas.inspect_result(detached).value == status
    assert subprocess.check_output([cli, "inspect", detached], timeout=90) == status
    rows = list(csv.DictReader((detached / "observations.csv").read_text().splitlines()))
    assert len(rows) == 3
    for axis, row in enumerate(rows):
        assert row["quantity"] == "displacement" and row["unit"] == "m"
        assert row["component"] == str(axis) and row["basis"] == "world"
        assert row["representation"] == "two_word"
        for key in ("value_hi", "value_lo", "radius", "time_hi_s", "time_lo_s"):
            assert row[key] == "0"
    print("3 zero displacements, detached CLI and Python status match")


if __name__ == "__main__":
    if not __debug__ or sys.platform != "linux":
        raise SystemExit("Run with assertions on Linux")
    command = Path(sys.argv[1]).resolve(strict=True)
    HELPERS["verify_installation"](command)
    verify(command, Path(sys.argv[2]).resolve())
