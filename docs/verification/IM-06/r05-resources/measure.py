"""Linux diagnostic. Pass the directory containing the instrumented CLI and module."""

import csv
import json
import os
import runpy
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

root = Path(__file__).resolve().parents[4]
fixtures = root / "tests/io/fixtures/r05-dead-traction-v1"
binary = Path(sys.argv[1]).resolve()
oracle = root / "docs/verification/IM-06/r05-si-requirements-v1/reference.py"
python_run = """
import sys
from pathlib import Path
import _uvlas
result = _uvlas.run(Path("case.json"), si_requirements=Path(sys.argv[1]))
assert not result.ok and result.failure.code == _uvlas.FailureCode.ResourceExceeded
"""
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(
    "case api trial prepare_ns equilibrium_ns publish_ns other_ns total_ns prepared_B solved_B published_B entry_KiB prepared_KiB solved_KiB published_KiB current_entry_KiB current_prepared_KiB current_solved_KiB current_published_KiB".split()
)
with tempfile.TemporaryDirectory() as workspace:
    work = Path(workspace)
    from contextlib import redirect_stdout

    with redirect_stdout(sys.stderr):
        runpy.run_path(str(oracle))["generate"](fixtures, work / "si")
    for kind in ("nastran", "gmsh", "parametric"):
        si = work / "si" / kind / "requirements.json"
        for api in ("cli", "python"):
            for trial in range(1, 4):
                folder = work / f"{kind}-{api}-{trial}"
                shutil.copytree(fixtures / kind, folder)
                cmd = (
                    [binary / "uvlas", "run", "case.json", "--si-requirements", si]
                    if api == "cli"
                    else [sys.executable, "-B", "-c", python_run, si]
                )
                start = time.monotonic_ns()
                run = subprocess.run(
                    cmd,
                    cwd=folder,
                    capture_output=True,
                    text=True,
                    env=dict(os.environ, PYTHONPATH=str(binary)),
                    timeout=30,
                )
                total = time.monotonic_ns() - start
                assert run.returncode == (5 if api == "cli" else 0), run.stderr
                status = json.loads((folder / "results/status.json").read_bytes())
                assert not status["completed"] and status["last_accepted"] is None
                assert status["failure"]["code"] == "ResourceExceeded"
                assert status["failure"]["operation"] == "LinearizeEquilibrium"
                rows = [s.split() for s in run.stderr.splitlines() if s.startswith("PHASE ")]
                assert [r[1] for r in rows] == ["entry", "prepared", "solved", "published"], rows
                t, sizes, rss, live = ([int(r[i]) for r in rows] for i in (2, 3, 4, 5))
                phases = [b - a for a, b in zip(t, t[1:])]
                writer.writerow(
                    [kind, api, trial, *phases, total - sum(phases), total, *sizes[1:], *rss, *live]
                )
