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
