"""CS-02, CS-03, IO4-06, J1-D08. Resume the real pending point after two test spectra."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

fixture, cli, inputs = (Path(p).resolve() for p in sys.argv[1:4])
binding = len(sys.argv) == 5
if binding:
    sys.path.insert(0, sys.argv[4])
    import uvlas


def install(folder):
    folder.mkdir()
    for suffix, name in [("json", "case.json"), ("si", "source.si")]:
        shutil.copyfile(inputs / f"solve-flutter-archive-free-zero.{suffix}", folder / name)
    return folder / "case.json", folder / "source.si"


def snapshot(root):
    return {
        p.relative_to(root): hashlib.sha256(p.read_bytes()).digest()
        for p in root.rglob("*")
        if p.is_file()
    }


def verify(model):
    raw = (model.parent / "results" / "status.json").read_bytes()
    status = json.loads(raw)
    if (
        status["ok"]
        or status["operation"] != "arnoldi.actions"
        or status["accepted_trial"] != {"branch": 1, "attempt": 2, "parent": 1, "speed_m_s": "7"}
        or status["pending_trial"] != {"branch": 1, "attempt": 3, "parent": 2, "speed_m_s": "8"}
        or (model.parent / "history").exists()
    ):
        raise AssertionError(status)
    if status["unresolved_ranges"] != [
        {"branch": 1, "lower_m_s": "6", "upper_m_s": "8", "last_accepted_m_s": "7"}
    ]:
        raise AssertionError("mechanical continuation cannot narrow spectral coverage")
    spectra = status["accepted_spectra"]
    if status["coverage"] != "unresolved" or len(spectra) != 2:
        raise AssertionError("incorrect accepted prefix")
    for attempt, point in enumerate(spectra, 1):
        if (
            point["trial"]
            != {
                "branch": 1,
                "attempt": attempt,
                "parent": attempt - 1,
                "speed_m_s": str(5 + attempt),
            }
            or Fraction(point["step_s"]) != Fraction(1, 4)
            or len(point["roots"]) != 2
        ):
            raise AssertionError(point["trial"])
        for root, sign in zip(point["roots"], (1, -1), strict=True):
            growth = list(map(Fraction, root["principal"]["growth_per_s"]))
            omega = list(map(Fraction, root["principal"]["angular_frequency_rad_s"]))
            # log(1+x) lies between x-x²/2 and x. The principal angle is ±pi/2.
            x = Fraction(1, 2**70)
            if (
                root["growth_sign"] != "unresolved"
                or root["real"] != [0, 0]
                or root["imag"] != [sign, sign * 2.0**-70]
                or not 0 < growth[0] <= growth[1]
                or growth[1] < 4 * (x - x * x / 2)
                or growth[0] > 4 * x
                or omega[0] > omega[1]
                or not all(Fraction(6283, 1000) < sign * w < Fraction(6284, 1000) for w in omega)
            ):
                raise AssertionError(root)
        groups = point["displacement_groups"]
        if attempt == 1 and groups:
            raise AssertionError("seed has a parent")
        if attempt == 2:
            for side in ("parent", "current"):
                if sorted(i for group in groups for i in group[side]) != [0, 1]:
                    raise AssertionError(groups)
    return raw


with tempfile.TemporaryDirectory() as tmp:
    base = Path(tmp)
    saved = base / "seed"
    install(saved)
    subprocess.run([fixture, "[.public-flutter-save]"], cwd=saved, check=True)
    parent = saved / "history"
    checkpoint = parent / "checkpoint-2"
    before = snapshot(parent)
    if not before or list(parent.iterdir()) != [checkpoint]:
        raise AssertionError("cadence or duplicate publication")
    case, si = install(base / "cli")
    args = [cli, "resume", checkpoint, "--case", case, "--si-requirements", si]
    result = subprocess.run(args, cwd=base, capture_output=True, check=False)
    if (
        result.returncode != 5
        or result.stdout
        or result.stderr.strip() != b"resume: arnoldi.actions"
    ):
        raise AssertionError((result.returncode, result.stdout, result.stderr))
    expected = verify(case)
    if binding:
        case, si = install(base / "python")
        answer = uvlas.resume(checkpoint, case=case, si_requirements=si)
        if answer.ok or answer.failure.operation != "arnoldi.actions" or verify(case) != expected:
            raise AssertionError("Python restart disagrees with CLI")
    if snapshot(parent) != before:
        raise AssertionError("selected checkpoint changed")
    broken = base / "checkpoint-2"
    shutil.copytree(checkpoint, broken)
    (broken / "chunk-flutter_point_v1_1.bin").unlink()
    case, si = install(base / "damaged")
    result = subprocess.run(
        [cli, "resume", broken, "--case", case, "--si-requirements", si],
        cwd=base,
        capture_output=True,
        check=False,
    )
    if (
        result.returncode == 0
        or (case.parent / "results").exists()
        or (case.parent / "history").exists()
    ):
        raise AssertionError("incomplete checkpoint entered the sweep")
