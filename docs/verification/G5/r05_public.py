"""Measure checked R-05 preparation, structural execution or the original run failure."""

import csv
import hashlib
import json
import os
import runpy
import shutil
import subprocess
import sys
import time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CASES = ROOT / "tests/io/fixtures/r05-dead-traction-v1"
ORACLE = ROOT / "docs/verification/IM-06/r05-si-requirements-v1/reference.py"
ROUTES = ("nastran", "gmsh", "parametric")
PYTHON_RUN = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import uvlas
answer = uvlas.run(
    Path("case.json"), si_requirements=Path(sys.argv[2]), wake_age_step_seconds="0.5"
)
if answer.ok or answer.failure.code != uvlas.FailureCode.Unsupported:
    raise SystemExit("unexpected run result")
print(answer.failure.operation)
"""
PYTHON_SOLVE = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import uvlas
answer = uvlas.run(Path("case.json"), si_requirements=Path(sys.argv[2]))
if not answer.ok:
    raise SystemExit(answer.failure.operation)
sys.stdout.buffer.write(answer.value)
"""
PYTHON_PREPARE = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import uvlas
answer = uvlas.prepare(Path("case.json"), si_requirements=Path(sys.argv[2]))
if not answer.ok or answer.value is not None:
    raise SystemExit("unexpected preparation result")
"""
STOP = {"ok": False, "last_accepted": None, "code": 1, "operation": "static.external"}


def check_output(directory, build):
    results = directory / "results"
    status = json.loads((results / "status.json").read_bytes())
    if status != STOP or (results / "observations.csv").exists():
        raise ValueError((directory, status))
    case = (directory / "case.json").read_bytes()
    if (results / "resolved-case.json").read_bytes() != case:
        raise ValueError(directory)
    proof = json.loads((results / "provenance.json").read_bytes())
    if proof != {
        "case_sha256": hashlib.sha256(case).hexdigest(),
        "wake_age_step_seconds": "1/2",
        "build": build,
    }:
        raise ValueError((directory, proof))


def verify_solution(folder, build, si, output):
    results = folder / "results"
    case = (folder / "case.json").read_bytes()
    proof = json.loads((results / "provenance.json").read_bytes())
    if (
        proof
        != {
            "case_sha256": hashlib.sha256(case).hexdigest(),
            "si_sha256": hashlib.sha256(si.read_bytes()).hexdigest(),
            "build": build,
        }
        or (results / "resolved-case.json").read_bytes() != case
    ):
        raise ValueError((folder, proof))
    status = json.loads((results / "status.json").read_bytes())
    if not status["ok"] or status["reason"] != "converged" or status["observations"] != 1:
        raise ValueError(status)
    if (results / status["file"]).read_bytes() != output:
        raise ValueError("returned bytes differ")
    comparison = (results / status["comparison_input"]).read_bytes()
    rows = list(csv.DictReader(comparison.decode().splitlines()))
    if len(rows) != 9 or list(csv.DictReader(output.decode().splitlines())) != rows[:3]:
        raise ValueError("unexpected component set")
    oracle = json.loads((folder / "observations.json").read_bytes(), parse_float=Decimal)
    references = {
        (row["id"], component["name"]): component
        for row in oracle["observations"]
        for component in row["components"]
    }
    error = Fraction()
    for index, row in enumerate(rows):
        if row["status"] != "computed" or row["axis"] != "xyz"[index % 3]:
            raise ValueError(row)
        component = ("", "F", "M")[index // 3] + row["axis"]
        ref = references.pop((row["id"], component))
        if row["unit"] != ref["unit"].replace("*", " ") or Fraction(row["radius"]) != 0:
            raise ValueError(row)
        error = max(
            error,
            abs(Fraction(row["center"]) - Fraction(ref["value"])) + Fraction(ref["uncertainty"]),
        )
    if references or error > Fraction(2, 10**12):
        raise ValueError((references, error))
    return [status["iterations"], f"{float(error):.8e}", hashlib.sha256(comparison).hexdigest()]


def measure(binary, workspace, *, prepare, solve):
    if len(os.sched_getaffinity(0)) != 1:
        raise RuntimeError("pin the driver and all children to one CPU")
    cli = binary / "uvlas"
    build = json.loads(subprocess.check_output([cli, "--build-info"]))
    if build["uncommitted_changes"] or build["configuration"] != "Release" or build["workers"] != 1:
        raise ValueError(build)
    workspace.mkdir()
    runpy.run_path(str(ORACLE))["generate"](CASES, workspace / "si")
    for route in ROUTES:
        case = CASES / route / "case.json"
        limits = json.loads(case.read_bytes())["resources"]
        if (limits["threads"], limits["maximum_memory_bytes"], limits["maximum_wall_seconds"]) != (
            1,
            67108864,
            10,
        ):
            raise ValueError(limits)
        catalog = json.loads(subprocess.check_output([cli, "si-catalog", case]))
        reference = json.loads((workspace / "si" / route / "catalog.json").read_bytes())
        if catalog != reference:
            raise ValueError(f"catalog mismatch: {route}")
    with (workspace / "timing.csv").open("w", newline="") as table:
        writer = csv.writer(table, lineterminator="\n")
        keys = ["run", "input", "api", "wall_ns", "max_rss_kib", "exit", "code", "operation"]
        writer.writerow(
            keys + (["iterations", "max_absolute", "comparison_sha256"] if solve else [])
        )
        actual = {}
        for trial in range(1, 4):
            for route in ROUTES:
                si = workspace / "si" / route / "requirements.json"
                for api in ("cli", "python"):
                    folder = workspace / f"{trial}-{route}-{api}"
                    shutil.copytree(CASES / route, folder)
                    if solve:
                        cmd = (
                            [cli, "run", "case.json", "--si-requirements", si]
                            if api == "cli"
                            else [sys.executable, "-I", "-B", "-c", PYTHON_SOLVE, binary, si]
                        )
                    elif prepare and api == "cli":
                        cmd = [cli, "prepare", "case.json", "--si-requirements", si]
                        expected = (0, b"Case preparation succeeded.\n", b"")
                    elif prepare:
                        cmd = [sys.executable, "-I", "-B", "-c", PYTHON_PREPARE, binary, si]
                        expected = (0, b"", b"")
                    elif api == "cli":
                        cmd = [
                            cli,
                            "run",
                            "case.json",
                            "--si-requirements",
                            si,
                            "--wake-age-step-seconds",
                            "0.5",
                        ]
                        expected = (2, b"", b"run: static.external\n")
                    else:
                        cmd = [sys.executable, "-I", "-B", "-c", PYTHON_RUN, binary, si]
                        expected = (0, b"static.external\n", b"")
                    command = ["/usr/bin/time", "-q", "-f", "%M", "-o", "rss", *cmd]
                    start = time.monotonic_ns()
                    run = subprocess.run(
                        command, cwd=folder, capture_output=True, check=False, timeout=30
                    )
                    elapsed = time.monotonic_ns() - start
                    (folder / "stdout").write_bytes(run.stdout)
                    (folder / "stderr").write_bytes(run.stderr)
                    if solve:
                        expected = (0, run.stdout, b"")
                    if (run.returncode, run.stdout, run.stderr) != expected:
                        raise ValueError((folder, run))
                    extra = []
                    if solve:
                        extra = verify_solution(folder, build, si, run.stdout)
                        if actual.setdefault(route, extra) != extra:
                            raise ValueError("inconsistent runs")
                    elif prepare:
                        if (folder / "results").exists():
                            raise ValueError(folder)
                    else:
                        check_output(folder, build)
                    rss = int((folder / "rss").read_text())
                    writer.writerow(
                        [
                            trial,
                            route,
                            api,
                            elapsed,
                            rss,
                            run.returncode,
                            "ok" if prepare or solve else "Unsupported",
                            "prepare" if prepare else "solve" if solve else STOP["operation"],
                            *extra,
                        ]
                    )


if __name__ == "__main__":
    if sys.argv[3:] not in ([], ["--prepare"], ["--solve"]):
        raise SystemExit("usage: r05_public.py BUILD OUTPUT [--prepare|--solve]")
    measure(
        Path(sys.argv[1]).resolve(),
        Path(sys.argv[2]).resolve(),
        prepare="--prepare" in sys.argv[3:],
        solve="--solve" in sys.argv[3:],
    )
