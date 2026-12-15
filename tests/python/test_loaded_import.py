"""R-05, IO4-01, IO4-02, V-USE: qualify imported geometry before the loaded solve."""

import hashlib
import json
import runpy
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
STATIC = runpy.run_path(str(HERE / "test_static_run.py"))
FIXTURES = HERE.parent / "io/fixtures/r05-dead-traction-v1"
IMPORTS = ("gmsh", "nastran")
ROLES = ("cli", "python")


def inputs(folder, kind, *, mismatch=None, visualize=False):
    folder.mkdir()
    load = runpy.run_path(str(HERE / f"{kind}_input.py"))[f"{kind}_input"]
    declare = load(folder, FIXTURES / kind)

    def imported(case):
        declare(case)
        if visualize:
            STATIC["enable_visualization"](case)
        if mismatch is not None:
            # Keep all file digests, the physical-condition fingerprint and the
            # SI declaration in agreement. Only the imported shell is different.
            item = case["model"]["geometry"][1]["sidecar" if kind == "gmsh" else "deck"]
            path = folder / item["path"]
            before = path.read_bytes()
            if kind == "gmsh":
                document = json.loads(before)
                document["shells"][0]["full_thickness"] = 21
                data = json.dumps(document).encode()
            elif mismatch == "stiffness":
                # Double E and G together, preserving the isotropic relation at nu=0.
                data = before.replace(b"MAT1,6,0.0002,0.0001,", b"MAT1,6,0.0004,0.0002,")
            else:
                data = before.replace(b"PSHELL,90,6,20.0", b"PSHELL,90,6,21.0")
            if data == before:
                raise ValueError("Missing original external property")
            path.write_bytes(data)
            item["sha256"] = hashlib.sha256(data).hexdigest()

    source, pressure, reference = STATIC["uniaxial_plate"](imported=imported)
    case = folder / "case.json"
    case.write_bytes(source)
    (folder / "observations.json").write_bytes(reference)
    requests = STATIC["requests"](case)
    (folder / "requests.json").write_bytes(STATIC["encode"](requests))
    return source, pressure, reference, requests


def files(folder):
    return {p.name: p.read_bytes() for p in folder.iterdir() if p.is_file()}


class LoadedImport(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.static = STATIC["StaticRun"]()

    def test_thickness_mismatch(self):
        for kind in IMPORTS:
            self.check_mismatch(kind, "thickness")

    def test_material_mismatch(self):
        self.check_mismatch("nastran", "stiffness")

    def check_mismatch(self, kind, mismatch):
        for visualize in (False, True):
            with self.subTest(kind=kind, visualize=visualize):
                self.check_rejection(kind, mismatch, visualize=visualize)

    def check_rejection(self, kind, mismatch, *, visualize):
        failures = []
        for role in ROLES:
            folder = self.root / f"{kind}-{role}-{visualize}"
            inputs(folder, kind, mismatch=mismatch, visualize=visualize)
            original = files(folder)
            case = folder / "case.json"
            requirements = folder / "requests.json"
            valid = subprocess.run(
                [STATIC["CLI"], "validate", case], capture_output=True, timeout=60, check=False
            )
            self.assertEqual(valid.returncode, 0, valid.stderr)
            for command, diagnostic in (
                ("prepare", "flat reference"),
                ("run", "flat equilibrium"),
            ):
                if role == "cli":
                    reply = subprocess.run(
                        [STATIC["CLI"], command, case, "--si-requirements", requirements],
                        capture_output=True,
                        timeout=60,
                        check=False,
                    )
                    self.assertEqual(reply.returncode, 2, reply.stderr)
                    self.assertEqual(reply.stdout, b"")
                    self.assertEqual(reply.stderr.strip(), f"{command}: {diagnostic}".encode())
                else:
                    api = STATIC["uvlas"]
                    reply = getattr(api, command)(case, si_requirements=requirements)
                    self.assertFalse(reply.ok)
                    self.assertEqual(reply.failure.code, api.FailureCode.InvalidInput)
                    self.assertEqual(reply.diagnostic, diagnostic)
                self.assertEqual(original, files(folder))
                if command == "prepare":
                    self.assertFalse((folder / "results").exists())
            result = files(folder / "results")
            self.assertEqual(set(result), {"status.json", "provenance.json", "resolved-case.json"})
            status = json.loads(result["status.json"])
            self.assertFalse(status["completed"])
            self.assertEqual(status["failure"]["code"], "InvalidInput")
            self.assertIsNone(status["last_accepted"])
            failures.append(result)
        self.assertEqual(*failures)

    def check_snapshot(self, kind, *, solve):
        api = STATIC["uvlas"]
        folder = self.root / kind
        source, load, reference, request = inputs(folder, kind)
        if kind == "gmsh":
            owner = api.load_case(folder / "case.json").value
        else:
            document = json.loads(source, parse_float=Decimal)
            owner = api.case_from_dict(document, reference_root=folder).value
            # The owned source preserves Decimal spelling, not the original JSON bytes.
            self.assertNotEqual(owner.source_sha256.hex(), request["source_sha256"])
            document.clear()
        catalog = api.si_catalog(owner).value
        request = STATIC["owned_requests"](owner)
        request["quantities"].reverse()
        si = self.root / f"{kind}-si.json"
        si.write_bytes(STATIC["encode"](request))
        # Change the manifest and each external input after ownership transfer.
        for path in folder.iterdir():
            path.write_bytes(b"invalid")
        original = folder
        if solve and sys.platform == "linux":
            folder = original.rename(self.root / f"moved-{kind}")
            original.mkdir()
        call = api.run if solve else api.prepare
        checked = call(owner, si_requirements=si)
        self.assertTrue(checked.ok, checked.diagnostic)
        self.assertEqual(api.si_catalog(owner).value, catalog)
        self.assertEqual(si.read_bytes(), STATIC["encode"](request))
        self.assertFalse(api.load_case(folder / "case.json").ok)
        if not solve:
            self.assertIsNone(checked.value)
            self.assertFalse((folder / "results").exists())
            return None
        if original != folder:
            self.assertFalse(any(original.iterdir()))
        report = files(folder / "results")
        saved = json.loads(report["resolved-case.json"])["original_case_utf8"].encode()
        self.assertEqual(hashlib.sha256(saved).digest(), owner.source_sha256)
        self.assertEqual(
            json.loads(saved, parse_float=Decimal), json.loads(source, parse_float=Decimal)
        )
        exact = self.static.check_loaded_reference(
            source, load, reference, request, expected_count=275 if kind == "gmsh" else 273
        )
        self.static.check_loaded_result(report, exact, saved, checkpoint="0")
        status = checked.value
        del owner, checked
        self.assertEqual(status, report["status.json"])
        return report["observations.csv"]

    def test_prepare_snapshot(self):
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(self.check_snapshot, kind, solve=False) for kind in IMPORTS]
            for job in jobs:
                self.assertIsNone(job.result())

    def test_run_snapshot(self):
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(self.check_snapshot, kind, solve=True) for kind in IMPORTS]
            self.assertEqual(jobs[0].result(), jobs[1].result())

    def test_loaded_imports(self):
        parametric, pressure, reference = STATIC["uniaxial_plate"]()
        baseline = json.loads(parametric, parse_float=Fraction)
        observations = json.loads(reference, parse_float=Fraction)["observations"]
        cases = {}
        originals = {}
        for kind in IMPORTS:
            for role in ROLES:
                folder = self.root / f"{kind}-{role}"
                source, load, document, request = inputs(folder, kind)
                self.assertEqual(pressure, load)
                model = json.loads(source, parse_float=Fraction)
                external = model["model"]["geometry"].pop()
                self.assertEqual(external["kind"], kind)
                self.assertEqual(
                    json.loads(document, parse_float=Fraction)["observations"], observations
                )
                for index, observation in enumerate(model["observations"]):
                    declaration = observation["comparison"]["reference"]["source"]
                    self.assertEqual(declaration["sha256"], hashlib.sha256(document).hexdigest())
                    declaration["sha256"] = baseline["observations"][index]["comparison"][
                        "reference"
                    ]["source"]["sha256"]
                self.assertEqual(model, baseline)
                exact = self.static.check_loaded_reference(
                    source, load, document, request, expected_count=275 if kind == "gmsh" else 273
                )
                cases[kind] = source, exact
                originals[folder] = files(folder)

        def run(kind, role):
            folder = self.root / f"{kind}-{role}"
            self.static.invoke_recovery(role, "run", folder, timeout=7300)
            self.assertEqual(originals[folder], files(folder))
            return files(folder / "results")

        with ThreadPoolExecutor(max_workers=4) as pool:
            jobs = {(k, r): pool.submit(run, k, r) for k in IMPORTS for r in ROLES}
            results = {pair: job.result() for pair, job in jobs.items()}
        records = {}
        for kind, (source, exact) in cases.items():
            outputs = {(r, "run"): results[kind, r] for r in ROLES}
            checked = self.static.check_loaded_run(outputs, exact, source)
            records[kind] = checked["observations.csv"]
        self.assertEqual(records["gmsh"], records["nastran"])

    @unittest.skipUnless(STATIC["CLI"].stem == "uvlas_test_resume_cli", "requires fixture writers")
    def test_moved_checkpoint(self):
        def trial(kind, role):
            name = f"{kind}-{role}"
            folder = self.root / name
            source, pressure, ref, request = inputs(folder, kind)
            expected = self.static.check_loaded_reference(
                source, pressure, ref, request, expected_count=275 if kind == "gmsh" else 273
            )
            original = files(folder)
            self.static.invoke_recovery(role, "save", folder, timeout=7300)
            self.assertEqual(files(folder), original)
            folder = folder.rename(self.root / f"moved-{name}")
            saved = files(folder / "checkpoint-7")
            rhs = self.static.check_loaded_rhs(saved)
            relocated = folder / "input"
            relocated.mkdir()
            for name in original:
                if name != "requests.json":
                    (folder / name).rename(relocated / name)
            request["quantities"].reverse()
            changed = STATIC["encode"](request)
            (folder / "requests.json").write_bytes(changed)
            # Only the Case parent contains valid mesh and sidecar bytes.
            for name in ("plate.msh", "plate.bdf", f"plate-{kind}.json"):
                if name in original:
                    (folder / name).write_bytes(b"invalid")
            self.static.invoke_recovery(role, "resume", folder, timeout=7300)
            self.assertEqual(files(folder / "checkpoint-7"), saved)
            self.assertEqual((folder / "requests.json").read_bytes(), changed)
            self.assertEqual(
                files(relocated), {k: v for k, v in original.items() if k != "requests.json"}
            )
            # Move only the results. Neither the source nor the saved state
            # is available relative to the directory passed to inspection.
            result = (relocated / "results").rename(self.root / f"report-{kind}-{role}")
            report = files(result)
            self.static.check_loaded_result(report, expected, source, checkpoint="7")
            self.check_metadata(report, source, request)
            return rhs, result, report

        with ThreadPoolExecutor(max_workers=4) as pool:
            jobs = {(k, r): pool.submit(trial, k, r) for k in IMPORTS for r in ROLES}
            results = {pair: job.result() for pair, job in jobs.items()}
        first_rhs, _, first_report = results["gmsh", "cli"]
        for (kind, role), (rhs, result, report) in results.items():
            self.assertEqual(rhs, first_rhs)
            self.assertEqual(report["observations.csv"], first_report["observations.csv"])
            self.assertEqual(report, results[kind, "cli"][2])
            other = "nastran" if kind == "gmsh" else "gmsh"
            self.check_inspection(role, result, report, results[other, role][2])

    def check_metadata(self, report, source, request):
        self.assertEqual(
            set(report),
            {"status.json", "provenance.json", "resolved-case.json", "observations.csv"},
        )
        status = json.loads(report["status.json"])
        provenance = json.loads(report["provenance.json"])
        ledger = json.loads(report["resolved-case.json"])
        digest = hashlib.sha256(source).hexdigest()
        self.assertEqual(status["exit_code"], 0)
        self.assertEqual(
            status["provenance_sha256"], hashlib.sha256(report["provenance.json"]).hexdigest()
        )
        self.assertEqual(
            provenance["resolved_case_sha256"],
            hashlib.sha256(report["resolved-case.json"]).hexdigest(),
        )
        self.assertEqual(provenance["original_case"]["sha256"], digest)
        self.assertEqual(ledger["source"]["sha256"], digest)
        self.assertEqual(int(ledger["source"]["byte_count"]), len(source))
        self.assertEqual(request["source_byte_count"], len(source))
        self.assertEqual(request["source_sha256"], digest)
        # The ledger follows the Case, even though resume was given reversed requests.
        rows = [
            {"path": entry["path"], "dimension": entry["dimension"], **entry["requirements"]}
            for entry in ledger["quantities"]
        ]
        self.assertEqual(rows, request["quantities"][::-1])

    def check_inspection(self, writer, result, report, foreign):
        api = STATIC["uvlas"]
        selectors = (
            ("status.json", (), {}),
            ("provenance.json", ("--provenance",), {"provenance": True}),
            ("resolved-case.json", ("--resolved-case",), {"resolved_case": True}),
        )

        def inspect(valid):
            for name, flags, options in selectors:
                if writer == "python":
                    cli = subprocess.run(
                        [STATIC["CLI"], "inspect", result, *flags],
                        check=False,
                        capture_output=True,
                        timeout=90,
                    )
                    self.assertEqual(cli.returncode, 0 if valid else 6, cli.stderr)
                    self.assertEqual(cli.stdout, report[name] if valid else b"")
                else:
                    reply = api.inspect_result(result, **options)
                    self.assertEqual(reply.ok, valid, reply.diagnostic)
                    if valid:
                        self.assertEqual(reply.value, report[name])
                    else:
                        self.assertEqual(reply.failure.code, api.FailureCode.InvalidInput)

        inspect(True)
        # These are genuine files from the other importer. Even though both
        # runs produced identical observations, their input chains differ.
        for name in ("provenance.json", "resolved-case.json"):
            self.assertNotEqual(foreign[name], report[name])
            (result / name).write_bytes(foreign[name])
            inspect(False)
            (result / name).write_bytes(report[name])
        inspect(True)
        self.assertEqual(files(result), report)


if __name__ == "__main__":
    unittest.main()
