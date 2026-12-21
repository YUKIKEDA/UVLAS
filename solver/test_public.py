"""G1: public entry points, independent static pilot and failure invariants."""

import copy
import importlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def check(condition, evidence):
    if not condition:
        raise AssertionError(evidence)


def main():
    cli, module, examples = map(Path, sys.argv[1:])
    sys.path.insert(0, str(module))
    engine = importlib.import_module("_uvlas")
    base = json.loads((examples / "plate.json").read_bytes())
    profile = json.loads((examples / "si.json").read_bytes())
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "試験 case.json"
        si = path.with_name("si.json")
        si.write_text(json.dumps(profile), encoding="utf8")

        def compare(data, status="ok", cancel=False):
            raw = data if isinstance(data, str) else json.dumps(data)
            path.write_text(raw, encoding="utf8")
            process = subprocess.run(
                [str(cli), "run", str(path), *(["--cancel"] if cancel else [])],
                capture_output=True,
                check=False,
            )
            result = json.loads(process.stdout)
            check(result == engine.run(path, cancel=cancel), result)
            check(result["code"] == process.returncode and result["status"] == status, result)
            codes = {"ok": 0, "invalid_input": 2, "nonconverged": 3, "cancelled": 130}
            check(result["code"] == codes[status], result)
            if status != "ok":
                check("tip_m" not in result and process.returncode != 0, result)
            else:
                limits = json.loads(si.read_bytes())
                for key, field in (
                    ("force", "force_residual_N"),
                    ("speed", "flow_residual_m_s"),
                    ("displacement", "correction_m"),
                ):
                    row = limits[key]
                    check(
                        0 <= result[field] <= row["absolute"] + row["relative"] * row["scale"],
                        result,
                    )
                for left, right in (("force_N", "reaction_N"), ("moment_Nm", "support_Nm")):
                    check(math.dist(result[left], [-x for x in result[right]]) < 1e-6, result)
            return result

        initial = compare(base)
        check(initial["backtracks"] > 0, initial)
        # Frozen independent Python calculation. Compare outputs, not iteration paths.
        for n, displacement, lift in (
            (1, 0.022701874522774668, 13.055535529584882),
            (2, 0.018473739321430847, 10.528932155564027),
        ):
            for sign in (-1, 0, 1):
                data = copy.deepcopy(base)
                for key in ("plate", "aero"):
                    data[key].update(nx=n, ny=2 * n)
                data["aero"]["angle"] = sign
                sample = compare(data)
                check(abs(sample["tip_m"][2] - sign * displacement) < 1e-8, sample)
                check(abs(sample["force_N"][2] - sign * lift) < 1e-6, sample)
        refined = copy.deepcopy(base)
        refined["aero"].update(nx=3, ny=6, spacing="cosine", edge_velocity="induced")
        refined["order"] = 6
        check(compare(refined)["spacing"] == "cosine", refined)
        compare(base, "cancelled", cancel=True)
        stopped = compare(dict(base, iterations=1), "nonconverged")
        check(stopped["iterations"] == 1 and stopped["message"] == "iteration limit", stopped)
        strict = copy.deepcopy(profile)
        for key in ("force", "speed", "displacement"):
            strict[key]["absolute"] *= 0.1
            strict[key]["relative"] *= 0.1
        si.write_text(json.dumps(strict), encoding="utf8")
        tight = compare(base)
        for key, limit in (("tip_m", 1e-9), ("force_N", 1e-6)):
            check(math.dist(initial[key], tight[key]) < limit, tight)
        strict["force"].update(scale=0)
        si.write_text(json.dumps(strict), encoding="utf8")
        compare(base, "invalid_input")
        si.write_text(json.dumps(profile), encoding="utf8")
        for section, key, value in [
            ("plate", "nx", 0),
            ("plate", "young", -1),
            ("plate", "poisson", 0.5),
            ("aero", "nx", 6000),
            ("axes", "normal", "-z"),
            ("units", "length", "mm"),
            ("aero", "spacing", "unknown"),
            ("plate", "ny", 1.5),
        ]:
            bad = copy.deepcopy(base)
            bad[section][key] = value
            compare(bad, "invalid_input")
        for bad in (
            dict(base, unknown=1),
            dict(base, support="free"),
            dict(base, order=4),
            dict(base, si_requirements="../si.json"),
            dict(base, si_requirements="missing.json"),
            '{"schema":0,' + json.dumps(base)[1:],
            dict(base, observation="root"),
            json.dumps(base).replace('"young": 100000000', '"young": 1e999'),
        ):
            compare(bad, "invalid_input")
        wrong = copy.deepcopy(profile)
        wrong["force"]["unit"] = "Pa"
        si.write_text(json.dumps(wrong), encoding="utf8")
        compare(base, "invalid_input")
        si.write_text(json.dumps(profile), encoding="utf8")
        check(compare(base) == initial, "failed attempts changed subsequent run")


if __name__ == "__main__":
    main()
