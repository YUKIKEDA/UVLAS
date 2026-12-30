"""CS-03, IO4-01/02/06. Equilibrium, transients and replay through the public interfaces."""

import csv
import hashlib
import json
import shutil
import struct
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

    def read(self, model, output, sign, intervals=1, *, free=False):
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
        if free:
            self.assertTrue(all(row["status"] == "computed" for row in rows))
            if sign:
                # The prescribed convection reference does not apply to a free wake.
                self.assertGreater(lift, 0)
                self.assertGreater(values["displacement", "m"], 0)
                self.assertGreater(status["iterations"], 0)
            else:
                self.check_zero_response(rows)
        else:
            self.assertAlmostEqual(float(lift), sign * 1.45942, delta=5e-6)
            self.assertAlmostEqual(
                float(values["displacement", "m"]), sign * 0.00210010, delta=5e-9
            )
        self.assertLess(abs(lift + values["reaction", "N"]), Fraction(1, 10**8))
        return status

    def check_zero_response(self, rows):
        for row in rows:
            self.assertEqual(row["status"], "computed")
            if row["quantity"] != "position":
                self.assertLessEqual(abs(Fraction(row["center"])), Fraction(row["radius"]))

    def free_equilibrium(self, name, sign):
        model = self.install(name, name)
        case = json.loads(model.read_bytes())
        self.assertEqual(case["analysis"]["wake"]["convection"]["kind"], "free")
        data = self.command(model, "0.25", 0, 2)
        status = self.read(model, data, sign, 2, free=True)
        if binding:
            other = self.install(name, name + "-python")
            answer = uvlas.run(
                uvlas.load_case(other).value,
                si_requirements=self.si,
                wake_age_step_seconds="0.25",
                wake_age_intervals=2,
            )
            if not answer.ok:
                self.fail(answer.failure.operation)
            self.assertEqual(self.read(other, answer.value, sign, 2, free=True), status)
            self.assertTrue(data == answer.value, "CLI and Python free equilibrium bytes differ")

    def test_free_equilibrium_zero(self):
        self.free_equilibrium("free-zero", 0)

    def test_free_equilibrium_plus(self):
        self.free_equilibrium("free-plus", 1)

    def check_interval(self, model, data, zero):
        folder = model.parent / "results"
        self.assertEqual((folder / "observations.csv").read_bytes(), data)
        status = json.loads((folder / "status.json").read_bytes())
        self.assertTrue(status["ok"])
        self.assertEqual(status["last_accepted"], 4)
        self.assertEqual(status["samples"], 5)
        self.assertEqual(status["observations"], 7)
        rows = list(csv.DictReader(data.decode().splitlines()))
        self.assertEqual(len(rows), 120)
        for n in range(5):
            group = rows[24 * n : 24 * (n + 1)]
            self.assertEqual({row["accepted"] for row in group}, {str(n)})
            self.assertEqual({row["segment"] for row in group}, {"0"})
            self.assertEqual({Fraction(row["time_s"]) for row in group}, {Fraction(n, 4)})
            self.assertEqual(len({row["id"] for row in group}), 7)
            if zero:
                self.check_zero_response(group)
            else:
                self.assertTrue(all(row["status"] == "computed" for row in group))
                lift = next(r for r in group if r["id"] == "3" and r["axis"] == "z")
                self.assertGreater(Fraction(lift["center"]), 0)
        return status

    def test_transient_equilibrium_interval(self):
        model = self.install("start-zero", "transient")
        data = self.command(model, "0.25", 0, 2)
        self.check_interval(model, data, True)
        if binding:
            other = self.install("start-zero", "transient-python")
            result = uvlas.run(
                uvlas.load_case(other).value,
                si_requirements=self.si,
                wake_age_step_seconds="0.25",
                wake_age_intervals=2,
            )
            if not result.ok:
                self.fail(result.failure.operation)
            self.assertTrue(result.value == data, "CLI and Python transient bytes differ")
            self.assertEqual((other.parent / "results/observations.csv").read_bytes(), data)

    def test_prescribed_resume(self):
        self.check_resume("start-zero")

    def test_free_resume(self):
        self.check_resume("start-free-zero")

    def check_resume(self, label):
        model = self.install(label, "save")
        case = json.loads(model.read_bytes())
        free = label in ("start-free-zero", "start-free-plus")
        self.assertEqual(
            case["analysis"]["wake"]["convection"]["kind"], "free" if free else "prescribed"
        )
        case["output"]["checkpoint"] = {
            "kind": "on",
            "every_steps": 2,
            "directory": "history",
            "retain": 2,
        }
        if free:
            scale = next(
                x for x in case["numerics"]["scales"] if x["field"] == "transport_residual"
            )
            scale["values"] = [0.03125, 0.25, 0.5]
        # This success case stages the complete endpoint, including the manifest.
        case["resources"]["checkpoint_temporary_bytes"] = 512 << 20
        raw = json.dumps(case, separators=(",", ":")).encode()
        model.write_bytes(raw)
        request = json.loads(self.si.read_bytes())
        request.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
        self.si.write_text(json.dumps(request), encoding="utf-8")
        full = self.command(model, "0.25", 0, 2)
        continuous = self.check_interval(model, full, label != "start-free-plus")
        saved = model.parent / "history/checkpoint-2"
        self.assertTrue((saved / "manifest.json").is_file())
        self.assertFalse((self.root / "history").exists())
        if free:
            self.check_transport_axes(saved, raw, request)
            # Zero lift alone cannot distinguish prescribed and induced convection.
            # The split wake block has a length prefix, version, three identity
            # words, physical epoch, transport and inherited row count.
            wake = (saved / "chunk-stencil_5_wake.bin").read_bytes()
            self.assertEqual(struct.unpack_from("<8s24xQQQ", wake, 8), (b"UVWAKE1\x03", 2, 1, 2))
        lines = full.splitlines(keepends=True)
        expected = b"".join(lines[:1] + lines[73:])
        self.assertEqual(len(expected.splitlines()), 49)
        for name in ["cli", "python"] if binding else ["cli"]:
            other = self.root / name / model.name
            other.parent.mkdir()
            other.write_bytes(raw)
            if name == "cli":
                # Recreate the interrupted directory with its committed parent.
                local = other.parent / "history/checkpoint-2"
                shutil.copytree(saved, local)
                args = [
                    cli,
                    "resume",
                    local,
                    "--wake-age-intervals",
                    "2",
                    "--si-requirements",
                    self.si,
                    "--wake-age-step-seconds",
                    "0.25",
                ]
                missing = subprocess.run(args, cwd=self.root, capture_output=True, check=False)
                self.assertEqual(missing.returncode, 2)
                result = subprocess.run(
                    [*args, "--case", other], cwd=self.root, capture_output=True, check=False
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                output = result.stdout
            else:
                answer = uvlas.resume(
                    saved,
                    case=other,
                    si_requirements=self.si,
                    wake_age_step_seconds="0.25",
                    wake_age_intervals=2,
                )
                if not answer.ok:
                    self.fail(answer.failure.operation)
                output = answer.value
            self.assertEqual(output, expected)
            self.assertEqual((other.parent / "results/observations.csv").read_bytes(), expected)
            status = json.loads((other.parent / "results/status.json").read_bytes())
            self.assertEqual((status["last_accepted"], status["samples"]), (4, 2))
            self.assertEqual(status["iterations"], continuous["iterations"])
            final = other.parent / "history/checkpoint-4"
            self.assertTrue((final / "manifest.json").is_file())
            if free:
                # Include both words of each floating-point value as well as
                # the two committed wake and structure histories.
                reference = model.parent / "history/checkpoint-4"
                chunks = sorted(reference.glob("chunk-stencil_*.bin"))
                self.assertEqual(len(chunks), 10)
                for chunk in chunks:
                    self.assertTrue(
                        (final / chunk.name).read_bytes() == chunk.read_bytes(), chunk.name
                    )
            self.assertEqual((other.parent / "history/checkpoint-2").exists(), name == "cli")

    def check_transport_axes(self, saved, raw, request):
        # The FD-10 coefficient is exactly 10^-12 and dt is 1/4 s.
        # All factors are powers of two. The nearest binary64 value of
        # 10^-12 lies below the exact bound, so no extra ulp is allowed.
        self.assertLess(Fraction(1e-12), Fraction(1, 10**12))
        velocity = [1e-12 / 32, 1e-12 / 4, 1e-12 / 2]
        position = [v / 4 for v in velocity]
        policy = (saved / "chunk-stencil_0_policy_forcing.bin").read_bytes()
        self.assertEqual(policy.count(struct.pack("<6d", *position, *velocity)), 1)
        for k in range(3):
            changed = json.loads(raw)
            scale = next(
                x for x in changed["numerics"]["scales"] if x["field"] == "transport_residual"
            )
            scale["values"][k] /= 2
            data = json.dumps(changed, separators=(",", ":")).encode()
            for name in ["cli", "python"] if binding else ["cli"]:
                with self.subTest(axis=k, api=name):
                    folder = self.root / f"changed-{k}-{name}"
                    folder.mkdir()
                    model = folder / "case.json"
                    model.write_bytes(data)
                    si = folder / "case.si"
                    updated = dict(request)
                    updated.update(
                        source_byte_count=len(data), source_sha256=hashlib.sha256(data).hexdigest()
                    )
                    si.write_text(json.dumps(updated), encoding="utf-8")
                    if name == "cli":
                        result = subprocess.run(
                            [
                                cli,
                                "resume",
                                saved,
                                "--case",
                                model,
                                "--si-requirements",
                                si,
                                "--wake-age-intervals",
                                "2",
                                "--wake-age-step-seconds",
                                "0.25",
                            ],
                            cwd=self.root,
                            capture_output=True,
                            check=False,
                        )
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, b"")
                    else:
                        result = uvlas.resume(
                            saved,
                            case=model,
                            si_requirements=si,
                            wake_age_step_seconds="0.25",
                            wake_age_intervals=2,
                        )
                        self.assertFalse(result.ok)
                        self.assertEqual(
                            result.failure.code, uvlas.FailureCode.CheckpointIncompatible
                        )
                    status = json.loads((folder / "results/status.json").read_bytes())
                    self.assertEqual((status["code"], status["operation"]), (16, "Recover"))
                    self.assertIsNone(status["last_accepted"])
                    self.assertFalse((folder / "results/observations.csv").exists())
                    self.assertFalse((folder / "history/checkpoint-4").exists())

    def test_transient_admission(self):
        for label, age, code in (
            ("start-zero", "0.5", 2),
            ("start-steps", "0.25", 5),
            ("start-rows", "0.25", 5),
        ):
            model = self.install(label, label)
            self.command(model, age, code, 2)
            folder = model.parent / "results"
            status = json.loads((folder / "status.json").read_bytes())
            self.assertFalse(status["ok"])
            self.assertIsNone(status["last_accepted"])
            self.assertFalse((folder / "observations.csv").exists())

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

    def install_traction(self, route, name, iterations=1000):
        fixtures = Path(__file__).resolve().parents[2] / "tests/io/fixtures/r05-dead-traction-v1"
        model = shutil.copytree(fixtures / route, self.root / name) / "case.json"
        # Debug and sanitizer runs check correctness, not the Release wall-time gate.
        raw = model.read_bytes().replace(
            b'"maximum_wall_seconds":10,', b'"maximum_wall_seconds":900,'
        )
        raw = raw.replace(
            b'"maximum_total_iterations":1000,',
            f'"maximum_total_iterations":{iterations},'.encode(),
        )
        model.write_bytes(raw)
        requirements = inputs.parent / "schema-inputs" / f"{route}.request"
        rows = json.loads(requirements.read_bytes())
        rows.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
        self.si.write_bytes(json.dumps(rows).encode())
        return model

    def read_traction(self, model, result):
        folder = model.parent / "results"
        status = json.loads((folder / "status.json").read_bytes())
        self.assertTrue(status["ok"])
        self.assertEqual(status["observations"], 1)
        self.assertTrue(0 < status["iterations"] <= 20)
        self.assertNotIn(
            "wake_age_step_seconds", json.loads((folder / "provenance.json").read_bytes())
        )
        self.assertEqual(result, (folder / "observations.csv").read_bytes())
        self.assertEqual([r["id"] for r in csv.DictReader(result.decode().splitlines())], ["1"] * 3)
        raw = (folder / status["comparison_input"]).read_bytes()
        values = list(csv.DictReader(raw.decode().splitlines()))
        self.assertEqual(len(values), 9)
        # Independent finite strain solution, applied reference area 2*0.00254.
        stretch = Fraction(1025, 1024)
        force = 10**11 * stretch * (stretch**2 - 1) * 2 * Fraction(127, 50000)
        expected = (0, Fraction(1, 512), 0, 0, -force, 0, force, 0, force)
        for index, (row, target) in enumerate(zip(values, expected, strict=True)):
            self.assertEqual(row["axis"], "xyz"[index % 3])
            self.assertEqual(row["unit"], ("m", "N", "N m")[index // 3])
            self.assertEqual(row["id"], "1" if index < 3 else "2")
            self.assertEqual(row["status"], "computed")
            self.assertEqual(Fraction(row["radius"]), 0)
            self.assertLessEqual(abs(Fraction(row["center"]) - target), Fraction(2, 10**12))
        return status, raw

    def test_traction_equilibrium(self):
        for route in ("parametric", "gmsh", "nastran"):
            with self.subTest(route=route):
                model = self.install_traction(route, route)
                self.command(model, "0.5", 2)
                self.command(model, None, 2, 1)
                if binding:
                    invalid = uvlas.run(
                        model,
                        si_requirements=self.si,
                        wake_age_step_seconds=0.5,
                        wake_age_intervals=2,
                    )
                    self.assertFalse(invalid.ok)
                    self.assertEqual(invalid.failure.operation, "run.no_wake")
                self.assertFalse((model.parent / "results").exists())
                cli_data = self.command(model, None, 0)
                expected = self.read_traction(model, cli_data)
                if binding:
                    other = self.install_traction(route, route + "-python")
                    case = uvlas.load_case(other).value
                    (other.parent / "observations.json").write_bytes(b"{}")
                    answer = uvlas.run(case, si_requirements=self.si)
                    if not answer.ok:
                        self.fail(answer.failure.operation)
                    self.assertEqual(answer.value, cli_data)
                    self.assertEqual(self.read_traction(other, answer.value), expected)

    def test_traction_iteration_budget(self):
        model = self.install_traction("parametric", "budget", iterations=1)
        self.command(model, None, 5)
        folder = model.parent / "results"
        status = json.loads((folder / "status.json").read_bytes())
        self.assertFalse(status["ok"])
        self.assertEqual(status["operation"], "execution.budget")
        for name in ("observations.csv", "comparison-input.csv"):
            self.assertFalse((folder / name).exists())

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
