"""Check the measured R-05 external and cumulative limits on fresh copies of one input."""

import csv
import hashlib
import importlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def check(build, measured, reference):
    with measured.open(newline="") as file:
        rows = list(csv.DictReader(file))
    limits = {int(r["case_forecast_B"]) for r in rows if r["input"] == "gmsh"}
    if len(limits) != 1:
        raise ValueError(limits)
    external = limits.pop()
    amounts = {int(r["product_owned_B"]) for r in rows if r["input"] == "gmsh"}
    if len(amounts) != 1 or min(amounts) <= external:
        raise ValueError(amounts)
    threshold = amounts.pop()
    sys.path.insert(0, str(build))
    uvlas = importlib.import_module("uvlas")

    raw = (reference / "1-gmsh-cli" / "case.json").read_bytes()
    sha = hashlib.sha256(raw).hexdigest().encode()
    requirements = (reference / "si" / "gmsh" / "requirements.json").read_bytes()
    expected = (reference / "1-gmsh-cli" / "results" / "comparison-input.csv").read_bytes()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        for budget in (external - 1, external, threshold - 1, threshold):
            data = raw.replace(
                b'"maximum_memory_bytes":67108864,',
                f'"maximum_memory_bytes":{budget},'.encode(),
            )
            if data == raw or len(data) != len(raw):
                raise ValueError("expected same-length mutation")
            si = path / "requirements.json"
            si.write_bytes(requirements.replace(sha, hashlib.sha256(data).hexdigest().encode()))
            accepted = budget == threshold
            for api in ("cli", "python", "loaded"):
                folder = path / f"{api}-{budget}"
                shutil.copytree(
                    reference / "1-gmsh-cli", folder, ignore=shutil.ignore_patterns("results")
                )
                case = folder / "case.json"
                case.write_bytes(data)
                if api == "cli":
                    answer = subprocess.run(
                        [build / "uvlas", "run", case, "--si-requirements", si],
                        capture_output=True,
                        check=False,
                    )
                    if answer.returncode != (0 if accepted else 5):
                        raise ValueError(answer.stderr)
                else:
                    source = uvlas.load_case(case).value if api == "loaded" else case
                    result = uvlas.run(source, si_requirements=si)
                    if result.ok != accepted or (
                        not accepted and result.failure.code != uvlas.FailureCode.ResourceExceeded
                    ):
                        raise ValueError("unexpected allocation decision")
                saved = folder / "results"
                status = json.loads((saved / "status.json").read_bytes())
                print(api, budget, status)
                if status["ok"] != accepted:
                    raise ValueError(status)
                if accepted:
                    if (saved / "comparison-input.csv").read_bytes() != expected:
                        raise ValueError("changed values")
                elif any(saved.glob("*.csv")):
                    raise ValueError("partial output")


if __name__ == "__main__":
    check(*(Path(value).resolve() for value in sys.argv[1:]))
