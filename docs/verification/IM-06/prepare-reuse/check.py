"""IO4-01/02: distinguish a retained input from a reusable structural preparation."""

import csv
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv.pop(1)).resolve() / "tests/python"))
import test_static_run as fixture

uvlas = fixture.uvlas


def exercise(t):
    case = t.chain_input()
    t.inputs(case)
    si = t.si.read_bytes()
    original = t.case.read_bytes()
    owner = uvlas.load_case(t.case).value
    request = json.loads(si)
    assert request["source_sha256"] == hashlib.sha256(original).hexdigest()
    assert request["source_byte_count"] == len(original)
    assert len(request["quantities"]) == 653
    baseline = None

    def check(label, ok=True, scale="1"):
        nonlocal baseline
        cli = t.prepare(t.case, "--si-requirements", t.si)
        path = uvlas.prepare(t.case, si_requirements=t.si)
        owned = uvlas.prepare(owner, si_requirements=t.si)
        print(label, cli.returncode, path.ok, owned.ok)
        assert not t.output.exists()
        assert (cli.returncode == 0) == ok == path.ok
        if not ok:
            assert cli.returncode == 2
            assert path.failure.code == uvlas.FailureCode.InvalidInput, path.failure.code
        assert owned.ok and owned.value is None
        value = uvlas.run(owner, si_requirements=t.si)
        assert value.ok
        resolved = json.loads((t.output / "resolved-case.json").read_bytes())
        assert resolved["original_case_utf8"].encode() == original
        assert len(resolved["quantities"]) == 653
        assert resolved["quantities"][0]["requirements"]["si_scale"] == scale
        raw = (t.output / "observations.csv").read_bytes()
        rows = list(csv.DictReader(raw.decode().splitlines()))
        assert len(rows) == 3
        for i, (row, expected) in enumerate(zip(rows, (Q(8009, 8000), 0, 0), strict=True)):
            assert row["quantity"] == "position" and int(row["component"]) == i
            factor = Q(2) ** int(row["exponent2"])
            hi, lo, radius = (Q(float(row[k])) * factor for k in ("value_hi", "value_lo", "radius"))
            assert abs(hi + lo - expected) <= radius < Q(1, 10**25)
        if baseline is None:
            baseline = raw
        assert baseline == raw
        t.output.rename(t.root / ("saved-" + label))

    check("original")
    for file, before, after in (
        (t.case, b'"results"', b'"resultx"'),
        (t.root / "chain.bdf", b"1000000.", b"2000000."),
        (t.root / "chain.json", b'"104"', b'"109"'),
    ):
        data = file.read_bytes()
        assert before in data and len(before) == len(after)
        file.write_bytes(data.replace(before, after, 1))
        check(file.name, False)
        file.write_bytes(data)
    t.case.write_bytes(original + b" ")
    check("whitespace", False)
    t.case.write_bytes(original)

    row = request["quantities"][0]
    request["quantities"].reverse()
    row["si_scale"] = {"numerator": "5", "denominator": "5"}
    t.si.write_bytes(fixture.encode(request))
    check("equivalent", scale=row["si_scale"])
    row["si_scale"] = "2"
    t.si.write_bytes(fixture.encode(request))
    check("new-scale", scale="2")
    request["quantities"].pop()
    t.si.write_bytes(fixture.encode(request))
    for call in (uvlas.prepare, uvlas.run):
        result = call(owner, si_requirements=t.si)
        assert not result.ok and result.failure.code == uvlas.FailureCode.InvalidInput
        assert not t.output.exists()
    t.si.write_bytes(si)
    check("retry")

    # Re-authentication is a new valid input, not proof of interchangeability.
    mapping = t.root / "chain.json"
    old = mapping.read_bytes()
    changed = old.replace(b"V-BEAM", b"V-TEST")
    assert len(old) == len(changed) and old != changed
    mapping.write_bytes(changed)
    case["model"]["geometry"][0]["sidecar"]["sha256"] = hashlib.sha256(changed).hexdigest()
    t.inputs(case)
    assert t.case.read_bytes() != original and t.case.stat().st_size == len(original)
    assert t.prepare(t.case, "--si-requirements", t.si).returncode == 0
    assert uvlas.prepare(t.case, si_requirements=t.si).ok
    assert not uvlas.prepare(owner, si_requirements=t.si).ok
    assert not t.output.exists()
    assert t.invoke(t.case, "--si-requirements", t.si).returncode == 0
    assert (t.output / "observations.csv").read_bytes() == baseline
    resolved = json.loads((t.output / "resolved-case.json").read_bytes())
    assert resolved["original_case_utf8"].encode() == t.case.read_bytes()
    print("new-sidecar", "fresh input accepted; old owner rejected new request")


if __debug__:
    test = fixture.StaticRun()
    test.setUp()
    try:
        exercise(test)
    finally:
        test.doCleanups()
else:
    raise RuntimeError("Assertions are required")
