"""Measure the original Linux R-05 run failure or checked plate preparation."""

import csv
import hashlib
import json
import os
import runpy
import shutil
import subprocess
import sys
import time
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


def measure(binary, workspace, *, prepare):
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
        writer.writerow(
            ["run", "input", "api", "wall_ns", "max_rss_kib", "exit", "code", "operation"]
        )
        for trial in range(1, 4):
            for route in ROUTES:
                si = workspace / "si" / route / "requirements.json"
                for api in ("cli", "python"):
                    folder = workspace / f"{trial}-{route}-{api}"
                    shutil.copytree(CASES / route, folder)
                    if prepare and api == "cli":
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
                    if (run.returncode, run.stdout, run.stderr) != expected:
                        raise ValueError((folder, run))
                    if prepare:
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
                            "ok" if prepare else "Unsupported",
                            "prepare" if prepare else STOP["operation"],
                        ]
                    )


if __name__ == "__main__":
    if sys.argv[3:] not in ([], ["--prepare"]):
        raise SystemExit("usage: r05_public.py BUILD OUTPUT [--prepare]")
    measure(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), prepare=len(sys.argv) == 4)
