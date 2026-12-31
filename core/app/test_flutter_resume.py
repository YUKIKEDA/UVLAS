"""CS-02, CS-03, IO4-06, J1-D08. Resume the real pending point after two test spectra."""

import hashlib
import json
import math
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


def install(folder, label):
    folder.mkdir()
    for suffix, name in [("json", "case.json"), ("si", "source.si")]:
        shutil.copyfile(inputs / f"{label}.{suffix}", folder / name)
    return folder / "case.json", folder / "source.si"


def snapshot(root):
    return {
        p.relative_to(root): hashlib.sha256(p.read_bytes()).digest()
        for p in root.rglob("*")
        if p.is_file()
    }


def rounded_down(value, exact):
    return Fraction(value) <= exact < Fraction(math.nextafter(value, math.inf))


def verify_mode(root, sign, offset_case):
    pair = root["right_pair"]
    if pair["order"] != 908 or (pair["backward"] is not None) != offset_case:
        raise AssertionError(pair)
    if offset_case:
        backward = pair["backward"]
        if (
            backward["observation"] != "1"
            or not rounded_down(backward["budget"], Fraction(1, 10**13))
            or not 0 < backward["upper"] <= backward["budget"]
        ):
            raise AssertionError(backward)
    for name in ("residual", "normalization"):
        bound = pair[name]
        if (
            bound["observation"] != "1"
            or not rounded_down(bound["budget"], Fraction(1, 10**12))
            or not 0 <= bound["upper"] <= bound["budget"]
        ):
            raise AssertionError(pair)
    if not pair["residual"]["upper"] > 0:
        raise AssertionError("lost the residual contributed by the low word")
    loads = root["next_endpoint"]
    origin = [[1, 0], [-2, 0], [0.5, 0]] if offset_case else [[0, 0]] * 3
    if loads["basis"] != "world" or loads["moment_origin_m"] != origin:
        raise AssertionError(loads)
    for part, direction in (("real", sign), ("imag", -sign)):
        for key, offset in (("force_N", -3), ("moment_N_m", 0)):
            channel = loads[part][key]
            if len(channel) != 3:
                raise AssertionError(channel)
            for axis, value in enumerate(channel):
                # Reassemble SI quantities independently from the stored words.
                power = Fraction(2) ** value["exponent"]
                center = sum(map(Fraction, value["center"])) * power
                radius = (
                    Fraction(value["local_radius"]) * power
                    + Fraction(value["mapping_radius_si"])
                    + Fraction(value["solve_radius_si"])
                )
                scale = Fraction(2) ** (axis + offset)
                if (
                    value["center"] != [direction, 2**-60]
                    or value["exponent"] != axis + offset
                    or value["local_radius"] != 2**-62
                    or center != (direction + Fraction(1, 2**60)) * scale
                    or radius != scale / 2**62 + Fraction(1, 2**80) + Fraction(1, 2**90)
                    or value["mapping_radius_si"] != 2**-80
                    or value["solve_radius_si"] != 2**-90
                ):
                    raise AssertionError((part, key, axis, value))


def verify(model, offset_case, terminal):
    pending = None if terminal else {"branch": 1, "attempt": 3, "parent": 2, "speed_m_s": "8"}
    raw = (model.parent / "results" / "status.json").read_bytes()
    status = json.loads(raw)
    if (
        status["ok"]
        or status["operation"] != ("flutter.coverage_unresolved" if terminal else "arnoldi.actions")
        or status["accepted_trial"] != {"branch": 1, "attempt": 2, "parent": 1, "speed_m_s": "7"}
        or status["pending_trial"] != pending
        or (model.parent / "history").exists()
    ):
        raise AssertionError(status)
    if terminal:
        if "failed_extraction" in status:
            raise AssertionError("terminal sweep has no failed extraction")
    else:
        diagnostic = status["failed_extraction"]
        if (
            diagnostic["attempts"] != 1
            or diagnostic["forward_limit"] != 1
            or diagnostic["forward_calls"] != 1
            or diagnostic["backend_actions"] != 2
            or diagnostic["backend_iterations"] is not None
            or diagnostic["converged"] is not None
        ):
            raise AssertionError(diagnostic)
    if status["unresolved_ranges"] != [
        {
            "branch": 1,
            "lower_m_s": "6",
            "upper_m_s": "7" if terminal else "8",
            "last_accepted_m_s": "7",
            "continuation": "reached_upper" if terminal else "pending",
        }
    ]:
        raise AssertionError("mechanical continuation cannot narrow spectral coverage")
    gaps = [
        "spectral_range",
        "physical_eligibility",
        "growth_uncertainty",
        "mode_correspondence",
    ]
    if not terminal:
        gaps.append("continuation")
    if status["coverage_gaps"] != gaps:
        raise AssertionError("incomplete sweep or unqualified modes were not reported")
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
        if point["conjugates"] != {
            "real": [],
            "nonreal": [{"positive": [0], "negative": [1], "direction": "exact_conjugate"}],
        }:
            raise AssertionError("incorrect conjugate directions after restore")
        for root, sign in zip(point["roots"], (1, -1), strict=True):
            verify_mode(root, sign, offset_case)
            growth = list(map(Fraction, root["principal"]["growth_per_s"]))
            omega = list(map(Fraction, root["principal"]["angular_frequency_rad_s"]))
            # log(1+x) lies between x-x²/2 and x. The principal angle is ±pi/2.
            x = Fraction(1, 2**70)
            if (
                root["multiplier_kind"] != "oscillatory"
                or root["at_static_boundary"] is not False
                or root["growth_sign"] != "unresolved"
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


def check(base, label, selector, offset_case):
    terminal = selector == "[.public-flutter-terminal]"
    operation = "flutter.coverage_unresolved" if terminal else "arnoldi.actions"
    saved = base / "seed"
    install(saved, label)
    subprocess.run([fixture, selector], cwd=saved, check=True)
    parent = saved / "history"
    checkpoint = parent / "checkpoint-2"
    before = snapshot(parent)
    if not before or list(parent.iterdir()) != [checkpoint]:
        raise AssertionError("cadence or duplicate publication")
    case, si = install(base / "cli", label)
    args = [cli, "resume", checkpoint, "--case", case, "--si-requirements", si]
    result = subprocess.run(args, cwd=base, capture_output=True, check=False)
    if (
        result.returncode != (4 if terminal else 5)
        or result.stdout
        or result.stderr.strip() != f"resume: {operation}".encode()
    ):
        raise AssertionError((result.returncode, result.stdout, result.stderr))
    expected = verify(case, offset_case, terminal)
    if binding:
        case, si = install(base / "python", label)
        answer = uvlas.resume(checkpoint, case=case, si_requirements=si)
        if (
            answer.ok
            or answer.failure.operation != operation
            or verify(case, offset_case, terminal) != expected
        ):
            raise AssertionError("Python restart disagrees with CLI")
    if snapshot(parent) != before:
        raise AssertionError("selected checkpoint changed")
    broken = base / "checkpoint-2"
    shutil.copytree(checkpoint, broken)
    (broken / "chunk-flutter_point_v1_1.bin").unlink()
    case, si = install(base / "damaged", label)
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


for name, tag, offset in (
    ("solve-flutter-archive-terminal-free-zero", "[.public-flutter-terminal]", False),
    ("solve-flutter-archive-free-zero", "[.public-flutter-save]", False),
    ("solve-flutter-archive-offset-free-zero", "[.public-flutter-offset]", True),
):
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp), name, tag, offset)
