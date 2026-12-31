"""IO4-01/02 and CS-03. Exercise prepare through the installed public boundaries."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

cli = Path(sys.argv[1]).resolve()
inputs = Path(sys.argv[2]).resolve()
binding = len(sys.argv) == 4
if binding:
    sys.path.insert(0, sys.argv[3])
    import uvlas


class Prepare(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.model = self.root / "翼" / "Case 01.json"
        self.model.parent.mkdir()
        self.si = self.root / "数量 別.si"
        self.install("solve-plus")

    def install(self, label):
        self.model.write_bytes((inputs / f"{label}.json").read_bytes())
        self.si.write_bytes((inputs / f"{label}.si").read_bytes())

    def command(self, *args, code):
        answer = subprocess.run(
            [cli, "prepare", *args],
            cwd=self.root,
            capture_output=True,
            check=False,
            timeout=300,
        )
        self.assertEqual(answer.returncode, code, answer)
        if code == 0:
            self.assertEqual(answer.stdout.splitlines(), [b"Case preparation succeeded."])
            self.assertEqual(answer.stderr, b"")
        else:
            self.assertEqual(answer.stdout, b"")
            self.assertTrue(answer.stderr)
        return answer

    def python(self, case, requirements, code):
        result = uvlas.prepare(case, si_requirements=requirements)
        if code == 0:
            if not result.ok:
                self.fail((result.failure.code, result.failure.operation))
            self.assertIsNone(result.value)
        else:
            self.assertFalse(result.ok)
            errors = {
                2: uvlas.FailureCode.InvalidInput,
                4: uvlas.FailureCode.PrecisionUnresolved,
                5: uvlas.FailureCode.ResourceExceeded,
            }
            self.assertEqual(result.failure.code, errors[code])
            with self.assertRaises(ValueError):
                _ = result.value

    def verify(self, code, request=None):
        if request is None:
            request = self.si
        self.command(self.model, "--si-requirements", request, code=code)
        if binding:
            self.python(self.model, request, code)

    def tearDown(self):
        self.assertFalse((self.root / "results").exists())
        self.assertFalse((self.model.parent / "results").exists())
        self.assertEqual(list(self.model.parent.iterdir()), [self.model])

    def test_transient_equilibrium_and_physical_perturbation(self):
        for label in ("solve-start", "solve-start-physical", "solve-start-zero"):
            with self.subTest(label=label):
                self.install(label)
                self.verify(0)
                if binding:
                    self.python(uvlas.load_case(self.model).value, self.si, 0)
                self.verify(2, inputs / "solve-plus.si")
        for label in ("solve-start-partial", "solve-start-branch"):
            with self.subTest(label=label):
                self.install(label)
                self.verify(2)

    def test_three_angles_without_publishing_results(self):
        for label in ("solve-zero", "solve-plus", "solve-minus"):
            with self.subTest(label=label):
                self.install(label)
                self.verify(0)
                self.assertEqual(self.model.read_bytes(), (inputs / f"{label}.json").read_bytes())
                self.assertEqual(self.si.read_bytes(), (inputs / f"{label}.si").read_bytes())

    def test_flutter_closed_window_prepares_endpoints_without_solving(self):
        for label, code, operation in (
            ("wide-search", 0, None),
            ("refined-free-plus", 0, None),
            ("duration-free-plus", 0, None),
            ("quarter-wide-search", 0, None),
            ("chord-free-plus", 2, "j1.static.rank"),
            ("archive-free-zero", 0, None),
            ("visit-global-free-zero", 5, "flutter.maximum_points"),
            ("visit-local-free-zero", 5, "flutter.branch_points"),
            ("short", 5, "plate.input"),
            ("half", 2, "flutter.fractional_window"),
        ):
            with self.subTest(label=label):
                self.install("solve-flutter-" + label)
                if operation is None:
                    self.verify(0)
                else:
                    answer = self.command(self.model, "--si-requirements", self.si, code=code)
                    self.assertEqual(answer.stderr.decode().strip(), f"prepare: {operation}")
                    if binding:
                        error = uvlas.prepare(self.model, si_requirements=self.si).failure
                        kinds = uvlas.FailureCode
                        self.assertEqual(
                            error.code, kinds.Unsupported if code == 2 else kinds.ResourceExceeded
                        )
                        self.assertEqual(error.operation, operation)
                self.assertEqual(set(self.root.iterdir()), {self.model.parent, self.si})
                self.assertEqual(set(self.model.parent.iterdir()), {self.model})

    def test_unsupported_rank_stops_before_extraction(self):
        self.install("solve-flutter-chord-free-plus")
        answer = subprocess.run(
            [cli, "run", self.model, "--si-requirements", self.si],
            cwd=self.root,
            capture_output=True,
            check=False,
            timeout=60,
        )
        self.assertEqual(answer.returncode, 2, answer)
        self.assertEqual(answer.stderr.decode().strip(), "run: j1.static.rank")
        folder = self.model.parent / "results"
        raw = (folder / "status.json").read_bytes()
        status = json.loads(raw)
        self.assertIsNone(status["last_accepted"])
        self.assertEqual(status["operation"], "j1.static.rank")
        self.assertNotIn("accepted_spectra", status)
        folder.rename(self.root / "cli-rank")
        if binding:
            error = uvlas.run(self.model, si_requirements=self.si).failure
            self.assertEqual(error.code, uvlas.FailureCode.Unsupported)
            self.assertEqual(error.operation, "j1.static.rank")
            self.assertEqual(raw, (folder / "status.json").read_bytes())
            folder.rename(self.root / "python-rank")

    def test_flutter_search_has_no_execution_claim(self):
        template = (inputs.parent / "schema-inputs" / "coupled_flutter.json").read_bytes()
        for keys, value, issue in (
            ("", None, "solver"),
            ("analysis.step", 0, "step"),
            ("analysis.intervals", [{"lower": 1, "upper": 1}], "interval"),
            ("analysis.intervals", [{"lower": 2, "upper": 1}], "interval"),
            ("analysis.intervals", [{"lower": -1, "upper": 1}], "search"),
            ("analysis.search.speed_absolute", -1, "search"),
            ("analysis.search.speed_relative", -1, "search"),
            ("analysis.search.growth_budget", -1, "search"),
            ("analysis.search.mode_association.mac_minimum", 1.1, "mac"),
            ("analysis.search.mode_association.mac_minimum", -1, "search"),
            ("analysis.search.mode_association.subspace_angle_maximum", -1, "search"),
            ("analysis.search.mode_association.eigenvalue_absolute", -1, "search"),
            ("analysis.search.mode_association.eigenvalue_relative", -1, "search"),
            ("analysis.search.coverage.require_physical", False, "coverage"),
            ("numerics.eigen.requirements.physical_coverage", False, "coverage"),
            ("numerics.eigen", {"kind": "none"}, "eigen"),
            ("analysis.branches.0.continuation.minimum_increment", 0, "continuation"),
            ("analysis.branches.0.continuation.initial_increment", 2, "continuation"),
            ("analysis.branches.0.continuation.minimum_increment", 2, "continuation"),
            ("analysis.branches.0.continuation.arclength.speed_scale", 0, "continuation"),
        ):
            with self.subTest(field=keys, value=value):
                case = json.loads(template)
                if keys:
                    target = case
                    *parents, leaf = keys.split(".")
                    for name in parents:
                        target = target[int(name) if name.isdecimal() else name]
                    target[leaf] = value
                self.model.write_bytes(json.dumps(case).encode())
                catalog = json.loads(subprocess.check_output([cli, "si-catalog", self.model]))
                catalog["schema"] = "uvlas.si-requirements/1"
                for row in catalog["quantities"]:
                    row.update(si_scale="1", absolute="1e-24", relative="1e-24")
                self.si.write_bytes(json.dumps(catalog).encode())
                expected = "flutter." + issue
                for command in ("prepare", "run"):
                    answer = subprocess.run(
                        [cli, command, self.model, "--si-requirements", self.si],
                        cwd=self.root,
                        capture_output=True,
                        check=False,
                        timeout=300,
                    )
                    self.assertEqual(answer.returncode, 2, answer)
                    self.assertEqual(answer.stdout, b"")
                    self.assertEqual(answer.stderr.decode().strip(), f"{command}: {expected}")
                    if binding:
                        failure = getattr(uvlas, command)(
                            self.model, si_requirements=self.si
                        ).failure
                        code = uvlas.FailureCode
                        self.assertEqual(
                            failure.code, code.InvalidInput if keys else code.Unsupported
                        )
                        self.assertEqual(failure.operation, expected)

    def test_flutter_output_policy_precedes_the_first_trial(self):
        self.install("solve-flutter-limited")
        case = json.loads(self.model.read_bytes())
        case["output"]["directory"] = "Results"
        raw = json.dumps(case, separators=(",", ":")).encode()
        self.model.write_bytes(raw)
        rows = json.loads(self.si.read_bytes())
        rows.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
        self.si.write_bytes(json.dumps(rows).encode())
        answer = subprocess.run(
            [cli, "run", self.model, "--si-requirements", self.si],
            cwd=self.root,
            capture_output=True,
            check=False,
            timeout=300,
        )
        self.assertEqual(answer.returncode, 2, answer)
        self.assertEqual(answer.stderr.decode().strip(), "run: run.output_policy")
        if binding:
            failure = uvlas.run(self.model, si_requirements=self.si).failure
            self.assertEqual(failure.code, uvlas.FailureCode.Unsupported)
            self.assertEqual(failure.operation, "run.output_policy")
        self.assertEqual(list(self.model.parent.iterdir()), [self.model])

    def test_flutter_run_enforces_point_and_operator_limits(self):
        for label, expected, status in (
            ("limited", "arnoldi.actions", 5),
            ("visit-global-free-zero", "flutter.maximum_points", 5),
            ("visit-local-free-zero", "flutter.branch_points", 5),
        ):
            self.install(f"solve-flutter-{label}")
            answer = subprocess.run(
                [cli, "run", self.model, "--si-requirements", self.si],
                cwd=self.root,
                capture_output=True,
                check=False,
                timeout=300,
            )
            self.assertEqual(answer.returncode, status, answer)
            self.assertEqual(answer.stdout, b"")
            self.assertEqual(answer.stderr.decode().strip(), f"run: {expected}")

            def read_failure(entry, label, expected):
                folder = self.model.parent / "results"
                self.assertEqual(
                    sorted(path.name for path in folder.iterdir()),
                    ["provenance.json", "resolved-case.json", "status.json"],
                )
                self.assertEqual(
                    (folder / "resolved-case.json").read_bytes(), self.model.read_bytes()
                )
                proof = json.loads((folder / "provenance.json").read_bytes())
                for key, path in (("case", self.model), ("si", self.si)):
                    self.assertEqual(
                        proof[key + "_sha256"], hashlib.sha256(path.read_bytes()).hexdigest()
                    )
                raw = (folder / "status.json").read_bytes()
                record = json.loads(raw)
                self.assertIs(record["ok"], False)
                self.assertIsNone(record["last_accepted"])
                self.assertIsNone(record["accepted_trial"])
                branches, upper = ([1], "8") if label == "limited" else ([2, 1], "9")
                self.assertEqual(
                    record["unresolved_ranges"],
                    [
                        {
                            "branch": branch,
                            "lower_m_s": "6",
                            "upper_m_s": upper,
                            "continuation": "pending",
                            "last_accepted_m_s": None,
                        }
                        for branch in branches
                    ],
                )
                self.assertNotIn("coverage_gaps", record)
                self.assertEqual(record["operation"], expected)
                self.assertEqual(record["code"], 12)
                if label == "limited":
                    pending = record["pending_trial"]
                    self.assertEqual(pending["speed_m_s"], "6")
                    self.assertEqual(pending["attempt"], 1)
                    self.assertEqual(pending["parent"], 0)
                    self.assertEqual(pending["branch"], 1)
                    diagnostic = record["failed_extraction"]
                    self.assertEqual(diagnostic["nev"], 1)
                    self.assertEqual(diagnostic["ncv"], 3)
                    self.assertEqual(diagnostic["attempts"], 1)
                    self.assertEqual(diagnostic["forward_limit"], 1)
                    self.assertEqual(diagnostic["forward_calls"], 1)
                    self.assertEqual(diagnostic["iteration_limit"], 100)
                    self.assertEqual(diagnostic["backend_actions"], 2)
                    self.assertIsNone(diagnostic["backend_iterations"])
                    self.assertIsNone(diagnostic["converged"])
                else:
                    self.assertNotIn("failed_extraction", record)
                    self.assertIsNone(record["pending_trial"])
                self.assertNotIn("residual", record)
                folder.rename(self.root / f"{entry}-{label}")
                return raw

            cli_status = read_failure("cli", label, expected)
            if binding:
                failure = uvlas.run(self.model, si_requirements=self.si).failure
                code = uvlas.FailureCode
                self.assertEqual(
                    failure.code,
                    code.ResourceExceeded,
                )
                self.assertEqual(failure.operation, expected)
                self.assertEqual(read_failure("python", label, expected), cli_status)
            self.assertEqual(list(self.model.parent.iterdir()), [self.model])

    def test_flutter_search_rejects_stale_si(self):
        self.model.write_bytes(
            (inputs.parent / "schema-inputs" / "coupled_flutter.json").read_bytes()
        )
        self.verify(2)

    def test_structural_traction_uses_checked_files_and_fresh_si(self):
        fixtures = Path(__file__).resolve().parents[2] / "tests/io/fixtures/r05-dead-traction-v1"
        requirements = inputs.parent / "schema-inputs"
        for route in ("parametric", "gmsh", "nastran"):
            with self.subTest(route=route):
                base = shutil.copytree(fixtures / route, self.root / route)
                path = base / "case.json"
                request = requirements / f"{route}.request"
                other = requirements / (
                    "gmsh.request" if route == "parametric" else "parametric.request"
                )
                self.command(path, "--si-requirements", request, code=0)
                self.command(path, "--si-requirements", other, code=2)
                if binding:
                    self.python(path, request, 0)
                    owned = uvlas.load_case(path)
                    self.assertTrue(owned.ok)
                # Observation data is external even for a parametric model.
                # A new acquisition must reject the substitution, while the
                # retained Case keeps its original checked bytes.
                (base / "observations.json").write_bytes(b"{}")
                self.command(path, "--si-requirements", request, code=2)
                if binding:
                    self.python(path, request, 2)
                    self.python(owned.value, request, 0)
                    self.python(owned.value, other, 2)
                self.assertFalse((base / "results").exists())

    def test_insufficient_quadrature_is_not_a_syntax_failure(self):
        # Keep the same material, observation set and generous execution budgets.
        case = json.loads(self.model.read_bytes())
        case["numerics"]["quadrature"]["structure"].update(
            surface_degree=7,
            thickness_points=7,
            independent_surface_degree=9,
            independent_thickness_points=9,
        )
        raw = json.dumps(case, separators=(",", ":")).encode()
        self.model.write_bytes(raw)
        rows = json.loads(self.si.read_bytes())
        rows.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
        self.si.write_bytes(json.dumps(rows).encode())
        self.verify(4)

    def test_si_binding_and_native_aliases(self):
        self.verify(2, inputs / "solve-minus.si")
        self.verify(2, self.model)
        alias = self.root / "同じ実体.si"
        alias.hardlink_to(self.model)
        self.verify(2, alias)
        # Changing one byte of the digest alone cannot be hidden by a
        # matching source length and matching quantities.
        rows = json.loads(self.si.read_bytes())
        digest = rows["source_sha256"]
        rows["source_sha256"] = ("1" if digest[0] == "0" else "0") + digest[1:]
        self.si.write_bytes(json.dumps(rows).encode())
        self.verify(2)
        self.si.write_bytes(b" " * 1_000_001)
        self.verify(5)

    def test_requirements_are_mandatory_and_keyword_only(self):
        option = "--si-requirements"
        self.command(self.model, code=2)
        self.command(self.model, option, code=2)
        self.command(self.model, option, self.si, option, self.si, code=2)
        if binding:
            with self.assertRaises(TypeError):
                uvlas.prepare(self.model)
            with self.assertRaises(TypeError):
                uvlas.prepare(self.model, self.si)

    @unittest.skipUnless(binding, "Python extension not selected")
    def test_owned_file_and_fresh_requirements(self):
        acquired = uvlas.load_case(self.model)
        self.assertTrue(acquired.ok)
        case = acquired.value
        raw = self.model.read_bytes()
        # Replace the open manifest contents with otherwise correct SI
        # bytes. Only the native identity check can reject this alias.
        alias = self.root / "取得済み.si"
        alias.hardlink_to(self.model)
        self.model.write_bytes(self.si.read_bytes())
        self.python(case, alias, 2)
        self.model.write_bytes(raw + b"\n")
        self.verify(2)
        self.python(case, self.si, 0)
        self.si.write_bytes((inputs / "solve-minus.si").read_bytes())
        self.python(case, self.si, 2)
        self.si.write_bytes((inputs / "solve-plus.si").read_bytes())
        self.python(case, self.si, 0)

    @unittest.skipUnless(binding, "Python extension not selected")
    def test_owned_dictionary_without_reference_root(self):
        document = json.loads(self.model.read_bytes(), parse_float=Decimal)
        document = dict(reversed(document.items()))
        acquired = uvlas.case_from_dict(document)
        self.assertTrue(acquired.ok)
        case = acquired.value
        document.clear()
        result = uvlas.si_catalog(case)
        self.assertTrue(result.ok)
        identity = json.loads(result.value)
        self.python(case, self.si, 2)  # The file and dictionary have different source bytes.
        rows = json.loads(self.si.read_bytes())
        for name in ("source_byte_count", "source_sha256"):
            rows[name] = identity[name]
        rows["quantities"].reverse()
        self.si.write_bytes(json.dumps(rows).encode())
        self.python(case, self.si, 0)
        self.python(case, inputs / "solve-minus.si", 2)
        self.assertEqual(uvlas.si_catalog(case).value, result.value)


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
