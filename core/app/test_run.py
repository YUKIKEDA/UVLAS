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

    def command(self, model, age, code):
        options = [] if age is None else ["--wake-age-step-seconds", age]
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

    def read(self, model, output, sign):
        folder = model.parent / "results"
        self.assertEqual((folder / "observations.csv").read_bytes(), output)
        self.assertEqual((folder / "resolved-case.json").read_bytes(), model.read_bytes())
        status = json.loads((folder / "status.json").read_bytes())
        self.assertTrue(status["ok"])
        self.assertEqual(status["reason"], "converged")
        self.assertEqual(status["observations"], 7)
        provenance = json.loads((folder / "provenance.json").read_bytes())
        self.assertEqual(provenance["wake_age_step_seconds"], "1/2")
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
