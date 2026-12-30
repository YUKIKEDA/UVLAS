"""CS-03, IO4-01/02. Static equilibrium across the public interfaces."""

import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

cli = Path(sys.argv[1]).resolve()
inputs = Path(sys.argv[2]).resolve()
binding = len(sys.argv) == 4
if binding:
    sys.path.insert(0, sys.argv[3])
    import uvlas


class StaticRun(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.si = self.root / "数量.si"

    def install(self, name, leaf):
        model = self.root / leaf / "翼.json"
        model.parent.mkdir()
        shutil.copyfile(inputs / f"solve-{name}.json", model)
        shutil.copyfile(inputs / f"solve-{name}.si", self.si)
        return model

    def command(self, model, age, code, intervals=None):
        options = [] if age is None else ["--wake-age-step-seconds", age]
        if intervals is not None:
            options[:0] = ["--wake-age-intervals", str(intervals)]
        result = subprocess.run(
            [cli, "run", model, *options, "--si-requirements", self.si],
            cwd=self.root,
            capture_output=True,
            check=False,
        )
        self.assertEqual(result.returncode, code, result.stderr)
        if code:
            self.assertEqual(result.stdout, b"")
        return result.stdout

    def read(self, model, output, sign, intervals=1):
        folder = model.parent / "results"
        self.assertEqual((folder / "observations.csv").read_bytes(), output)
        self.assertEqual((folder / "resolved-case.json").read_bytes(), model.read_bytes())
        status = json.loads((folder / "status.json").read_bytes())
        self.assertTrue(status["ok"])
        self.assertEqual(status["reason"], "converged")
        self.assertEqual(status["observations"], 7)
        provenance = json.loads((folder / "provenance.json").read_bytes())
        self.assertEqual(provenance["wake_age_step_seconds"], str(Fraction(1, 2 * intervals)))
        self.assertEqual(provenance["wake_age_intervals"], intervals)
        for key, path in [("case", model), ("si", self.si)]:
            self.assertEqual(
                provenance[key + "_sha256"], hashlib.sha256(path.read_bytes()).hexdigest()
            )
        rows = list(csv.DictReader(output.decode().splitlines()))
        self.assertEqual(len(rows), 24)
        self.assertEqual(len({r["id"] for r in rows}), 7)
        values = {
            (r["quantity"], r["unit"]): Fraction(r["center"]) for r in rows if r["axis"] == "z"
        }
        lift = values["force", "N"]
        self.assertAlmostEqual(float(lift), sign * 1.45942, delta=5e-6)
        self.assertAlmostEqual(float(values["displacement", "m"]), sign * 0.00210010, delta=5e-9)
        self.assertLess(abs(lift + values["reaction", "N"]), Fraction(1, 10**8))
        return status

    def test_equilibrium(self):
        for name, sign in [("zero", 0), ("plus", 1), ("minus", -1)]:
            with self.subTest(case=name):
                model = self.install(name, name)
                data = self.command(model, "0.5", 0)
                status = self.read(model, data, sign)
                if binding:
                    other = self.install(name, name + "-python")
                    case = uvlas.load_case(other).value if not sign else other
                    answer = uvlas.run(case, si_requirements=self.si, wake_age_step_seconds="5e-1")
                    if not answer.ok:
                        self.fail(answer.failure.operation)
                    self.assertEqual(self.read(other, answer.value, sign), status)
                    self.assertTrue(data == answer.value, "CLI and Python observation bytes differ")
        self.assertFalse((self.root / "results").exists())

    def test_two_intervals_retain_wake_length(self):
        model = self.install("plus", "strips")
        data = self.command(model, "0.25", 0, 2)
        status = self.read(model, data, 1, 2)
        if binding:
            other = self.install("plus", "strips-python")
            answer = uvlas.run(
                uvlas.load_case(other).value,
                si_requirements=self.si,
                wake_age_step_seconds=0.25,
                wake_age_intervals=2,
            )
            if not answer.ok:
                self.fail(answer.failure.operation)
            self.assertEqual(self.read(other, answer.value, 1, 2), status)
            self.assertEqual(data, answer.value)

    def test_interval_limits(self):
        model = self.install("zero", "capacity")
        for bad in [0, -1, 2**32, "2.5", ""]:
            self.command(model, "0.25", 2, bad)
        if binding:
            for count in [0, -1, 2**32, True, 1.5, "2", None]:
                answer = uvlas.run(
                    model,
                    si_requirements=self.si,
                    wake_age_step_seconds=0.25,
                    wake_age_intervals=count,
                )
                self.assertFalse(answer.ok)
                self.assertEqual(answer.failure.operation, "run.wake_age_intervals")
        folder = model.parent / "results"
        self.assertFalse(folder.exists())
        self.command(model, "0.25", 5, 101)
        self.assertFalse((folder / "observations.csv").exists())
        self.assertEqual(
            json.loads((folder / "status.json").read_bytes())["operation"], "plate.wake_rows"
        )

    def test_invalid_and_conflicting_output(self):
        model = self.install("zero", "input")
        folder = model.parent / "results"
        for age in [None, "0", "-1", "nan"]:
            self.command(model, age, 2)
            self.assertFalse(folder.exists())
        self.si.write_bytes(b"{}")
        self.command(model, "1", 2)
        status = folder / "status.json"
        before = status.read_bytes()
        self.assertFalse(json.loads(before)["ok"])
        self.assertFalse((folder / "observations.csv").exists())
        self.command(model, "1", 6)
        self.assertEqual(status.read_bytes(), before)
        self.assertFalse(list(model.parent.glob(".uvlas-stage-*")))

    @unittest.skipUnless(binding, "Python binding")
    def test_bad_step_conversion(self):
        model = self.install("zero", "input")
        case = uvlas.load_case(model).value
        for source in (model, case):
            for age in ("\ud800", "1\0", "1" * 1025, 10**1024, 10**5000, True, object()):
                result = uvlas.run(source, si_requirements=self.si, wake_age_step_seconds=age)
                self.assertFalse(result.ok)
                self.assertEqual(result.failure.code, uvlas.FailureCode.InvalidInput)
                self.assertEqual(result.failure.operation, "run.wake_age_step_seconds")
        self.assertFalse((model.parent / "results").exists())

    @unittest.skipUnless(binding, "Python binding")
    def test_bad_path_conversion(self):
        model = self.install("zero", "input")
        case = uvlas.load_case(model).value
        for path in ("bad\0name", b"bad\0name", Path("bad\0name")):
            for result in (
                uvlas.load_case(path),
                uvlas.case_from_dict({}, reference_root=path),
                uvlas.prepare(path, si_requirements=self.si),
                uvlas.prepare(case, si_requirements=path),
                uvlas.run(path, si_requirements=self.si, wake_age_step_seconds=1),
                uvlas.run(model, si_requirements=path, wake_age_step_seconds=1),
                uvlas.run(case, si_requirements=path, wake_age_step_seconds=1),
            ):
                self.assertFalse(result.ok)
                self.assertEqual(result.failure.code, uvlas.FailureCode.InvalidInput)
                self.assertEqual(result.failure.operation, "python.path")
        self.assertFalse((model.parent / "results").exists())
        with self.assertRaises(TypeError):
            uvlas.load_case(1)
        self.assertTrue(uvlas.load_case(model).ok)

    @unittest.skipUnless(binding, "Python binding")
    def test_dictionary(self):
        model = self.install("zero", "input")
        doc = json.loads(model.read_bytes(), parse_float=Decimal)
        for root in [None, model.parent]:
            case = uvlas.case_from_dict(doc, reference_root=root).value
            identity = json.loads(uvlas.si_catalog(case).value)
            requirements = json.loads(self.si.read_bytes())
            for key in ("source_byte_count", "source_sha256"):
                requirements[key] = identity[key]
            self.si.write_bytes(json.dumps(requirements).encode())
            answer = uvlas.run(case, si_requirements=self.si, wake_age_step_seconds=0.5)
            if root is None:
                self.assertFalse(answer.ok)
                self.assertFalse((model.parent / "results").exists())
            else:
                if not answer.ok:
                    self.fail(answer.failure.operation)
                self.assertEqual(answer.value, (root / "results" / "observations.csv").read_bytes())


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
