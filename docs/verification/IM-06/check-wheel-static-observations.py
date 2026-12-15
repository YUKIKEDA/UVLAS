"""V-USE, IO4-01/02: compare wheel and CLI CSV with the accepted-state C++ comparison."""

import argparse
import csv
import hashlib
import importlib.metadata
import json
import runpy
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

import _uvlas

# Frozen before solving: Case, comparison file and explicit SI requirements.
INPUT_HASHES = {
    "zero": (
        "3bef074203b5951baec5b1e7108416f63f8a30241f621845af3b433f54100f95",
        "f5944916eecba6aff3151c4de9d8e80a7775b03dceddf556bed85eb9c845c1e3",
        "b2ac9ec3b9c9c1bc632321a21f9c8b67a2b4e777d75baf6a20c77fc9c63df182",
    ),
    "thresholds": (
        "4bfa58505bd874075a31349438785086fab30952699438d3d61c87e2b0ffc9f6",
        "f4ea15e0ad4070d2452b092dfc5fb0bf80171dd18580c0a054a5aa001dce9e18",
        "2889b0d8a3540dde48355db837dca21404d5eacde362cb29d42262665d02db7f",
    ),
}
ROUTES = ("cli", "python", "internal")
SCRIPT = Path(__file__).resolve()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_installation(cli):
    # The installed extension and the CLI must be the two binaries recorded by
    # the same native Release build, with no fixture writer linked into either.
    dist = importlib.metadata.distribution("uvlas-private-rehearsal")
    stamp = json.loads(dist.read_text("uvlas-runtime-artifacts.json"))
    assert stamp["schema"] == "uvlas.runtime-artifact-producer/1"
    build = stamp["build_info"]
    assert build["configuration"] == "Release" and not build["uncommitted_changes"]
    assert json.loads(subprocess.check_output([cli, "--build-info"])) == build
    extension = Path(_uvlas.__file__).resolve()
    assert extension == Path(dist.locate_file(extension.name)).resolve()
    for kind, path in (("extension", extension), ("cli", cli)):
        assert digest(path.read_bytes()) == stamp["artifacts"][kind]["sha256"]
    print(build["commit"], dist.version, flush=True)


def fixture_functions(cli, script="test_static_run.py"):
    path = SCRIPT.parents[3] / "tests/python" / script
    original = sys.argv
    try:
        sys.argv = [str(path), str(Path(_uvlas.__file__).parent), str(cli)]
        return runpy.run_path(str(path))
    finally:
        sys.argv = original


def inputs(fixture, kind):
    case = fixture["flat_input"](1)
    reference = fixture["zero_displacement_reference"](case)
    if kind == "thresholds":
        document = json.loads(reference)
        observation = document["observations"][0]
        components = observation["components"]
        # x: equal to the fixed limit. y: equal to the Case limit. z: over both.
        uncertainty = [1e-10, 0.125, 0.1]
        for component, error in zip(components, uncertainty, strict=True):
            component["uncertainty"] = error
        observation["components"] = components[1:] + components[:1]
        reference = fixture["encode"](document)
        declaration = case["observations"][0]["comparison"]["reference"]
        declaration["columns"] = ["z", "x", "y"]
        declaration["uncertainty"] = uncertainty[2:] + uncertainty[:2]
        declaration["source"]["sha256"] = digest(reference)
    return {"case.json": fixture["encode"](case), "observations.json": reference}


def solve(folder, route, cli, probe):
    if route == "cli":
        command = [cli, "run", "case.json", "--si-requirements", "requests.json"]
    elif route == "python":
        command = [sys.executable, "-I", SCRIPT, "--worker"]
    else:
        command = [probe]
    data = subprocess.check_output(command, cwd=folder, timeout=7200)
    if route == "internal":
        (folder / "comparison.txt").write_bytes(data)
    else:
        assert data == b""


def worker():
    reply = _uvlas.run("case.json", si_requirements="requests.json")
    assert reply.ok, reply.diagnostic
    status = reply.value
    del reply
    assert status == Path("results/status.json").read_bytes()


def compare(folder, kind):
    def read(path):
        return json.loads(path.read_bytes(), parse_float=Fraction)

    def outputs(route):
        return {p.name: p.read_bytes() for p in (folder / route / "results").iterdir()}

    files = outputs("python")
    assert files == outputs("cli")
    status = json.loads(files["status.json"])
    provenance = json.loads(files["provenance.json"])
    assert status["completed"]
    assert status["provenance_sha256"] == digest(files["provenance.json"])
    assert provenance["resolved_case_sha256"] == digest(files["resolved-case.json"])
    assert provenance["original_case"]["sha256"] == INPUT_HASHES[kind][0]
    assert _uvlas.inspect_result(folder / "python/results").value == files["status.json"]
    case = read(folder / "python/case.json")
    reference = read(folder / "python/observations.json")["observations"][0]
    components = {item["name"]: item for item in reference["components"]}
    assert set(components) == set("xyz")
    assert case["units"]["length"] == "m"
    declaration = case["observations"][0]["comparison"]["reference"]
    assert declaration["source"]["sha256"] == INPUT_HASHES[kind][1]
    for name, u in zip(declaration["columns"], declaration["uncertainty"], strict=True):
        assert components[name]["uncertainty"] == u
    # A5-01 zero quantity bound for a one-metre plate, independent of Case scale.
    assert case["model"]["geometry"][0]["reference_length"] == 1
    fixed = Fraction(1, 10**10)
    budget = case["observations"][0]["budget"]
    rows = list(csv.DictReader(files["observations.csv"].decode().splitlines()))
    actual = (folder / "internal/comparison.txt").read_text().splitlines()
    assert len(rows) == len(actual) == 3
    outcomes = []
    for i, (row, line) in enumerate(zip(rows, actual, strict=True)):
        assert row["observation"] == reference["id"] and int(row["component"]) == i
        assert row["basis"] == "world" and row["quantity"] == "displacement"
        assert row["time_hi_s"] == row["time_lo_s"] == row["checkpoint"] == "0"
        assert row["reference_point"] == "/observations/0/point"
        ref = components["xyz"[i]]
        assert row["unit"] == ref["unit"] == "m"
        assert row["representation"] == "two_word" and row["exponent2"] == "0"
        high, low, radius = (Fraction(row[k]) for k in ("value_hi", "value_lo", "radius"))
        assert high == low == radius == ref["value"] == 0
        center = high + low
        error = max(abs(center + sign * radius - ref["value"]) for sign in (-1, 1))
        error += ref["uncertainty"]
        limit = budget["absolute"][i] + budget["relative"][i] * budget["scale"][i]
        index, measured, policy, within_case, within_fixed = line.split()
        assert (int(index), Fraction(measured), Fraction(policy)) == (i, error, limit)
        result = (error <= limit, error <= fixed)
        assert (int(within_case), int(within_fixed)) == result
        outcomes.append(result)
        print(kind, "xyz"[i], error, limit, fixed, *result)
    if kind == "zero":
        assert outcomes == [(True, True)] * 3
    else:
        assert outcomes == [(True, True), (True, False), (False, False)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cli", type=Path)
    parser.add_argument("probe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    cli, probe = args.cli.resolve(strict=True), args.probe.resolve(strict=True)
    verify_installation(cli)
    fixture = fixture_functions(cli)
    jobs = {}
    if not args.verify_only:
        args.work.mkdir()
    for kind, expected in INPUT_HASHES.items():
        for route in ROUTES:
            folder = args.work / kind / route
            data = inputs(fixture, kind)
            if not args.verify_only:
                folder.mkdir(parents=True)
                for name, value in data.items():
                    (folder / name).write_bytes(value)
            requests = fixture["requests"](folder / "case.json")
            data["requests.json"] = fixture["encode"](requests)
            if not args.verify_only:
                (folder / "requests.json").write_bytes(data["requests.json"])
            hashes = tuple(digest(value) for value in data.values())
            assert hashes == expected, (kind, route, hashes)
            print(kind, route, *hashes, flush=True)
            jobs[folder] = route, data
    if not args.verify_only:
        with ThreadPoolExecutor(max_workers=4) as pool:
            tasks = [pool.submit(solve, f, r, cli, probe) for f, (r, _) in jobs.items()]
            for task in tasks:
                task.result()
    for folder, (_, data) in jobs.items():
        for name, value in data.items():
            assert (folder / name).read_bytes() == value
    for kind in INPUT_HASHES:
        compare(args.work / kind, kind)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        main()
