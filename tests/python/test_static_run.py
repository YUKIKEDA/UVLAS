"""IO4-01, IO4-02, IO4-05, FD-08, FD-11: exercise both public static file entries."""

import csv
import hashlib
import importlib
import json
import struct
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv.pop(1)).resolve()))
CLI = Path(sys.argv.pop(1)).resolve()
PROBE = None
if sys.argv[1:2] == ["--probe"]:
    del sys.argv[1]
    PROBE = Path(sys.argv.pop(1)).resolve()
uvlas = importlib.import_module("_uvlas")


def flat_input(iterations):
    # Use the R-05 topology and Case rules, but prescribe zero traction on an
    # undeformed, homogeneous square. No R-05 expected result is reused here.
    root = Path(__file__).resolve().parents[1]
    source = root / "io/fixtures/r05-dead-traction-v1/parametric/case.json"
    case = json.loads(source.read_bytes())
    model = case["model"]
    patch = model["geometry"][0]
    patch.update(
        reference_length=1,
        frame={"origin": [0, 0, 0], "rotation": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]},
    )
    patch["thickness"]["values"] = [0.02] * 4
    model["materials"][0].update(young=200, density=5)
    shell = model["shells"][0]
    shell["layers"][0]["axis"]["direction"]["value"] = [1, 0, 0]
    shell["loads"][0]["spatial"]["value"] = [0, 0, 0]
    case["observations"].pop()
    observation = case["observations"][0]
    observation["comparison"]["reference"] = {"kind": "none"}
    observation["point"]["coordinates"] = [0.75, 0.25, 0.5]
    observation["budget"].update(scale=[2, 2, 1], absolute=[0.0625] * 3, relative=[0.03125] * 3)
    case["resources"].update(
        maximum_wall_seconds=7200,
        maximum_memory_bytes=1 << 40,
        maximum_total_iterations=iterations,
        checkpoint_temporary_bytes=0,
    )
    return case


def encode(case):
    return json.dumps(case, ensure_ascii=False, separators=(",", ":")).encode()


def requests(path):
    catalog = json.loads(uvlas.si_catalog(uvlas.load_case(path).value).value)
    catalog["schema"] = "uvlas.si-requirements/1"
    for row in catalog["quantities"]:
        row.update(si_scale="1", absolute="1e-25", relative="1e-25")
    return catalog


class StaticRun(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.case = self.root / "平板 input.json"
        self.si = self.root / "要求.json"
        self.output = self.root / "results"

    def inputs(self, case):
        self.case.write_bytes(encode(case))
        self.si.write_bytes(encode(requests(self.case)))

    def invoke(self, *args):
        return subprocess.run(
            [str(CLI), "run", *map(str, args)], capture_output=True, timeout=3600, check=False
        )

    def prepare(self, *args):
        return subprocess.run(
            [str(CLI), "prepare", *map(str, args)], capture_output=True, timeout=3600, check=False
        )

    def test_prepare_inputs(self):
        self.inputs(flat_input(0))
        flag = "--si-requirements"
        for args in (
            (self.case,),
            (self.case, flag, self.si, flag, self.si),
            (flag, flag, self.si),
        ):
            rejected = self.prepare(*args)
            self.assertEqual(rejected.returncode, 2)
            self.assertIn(b"Usage:", rejected.stderr)
        with self.assertRaises(TypeError):
            uvlas.prepare(self.case)
        with self.assertRaises(TypeError):
            uvlas.prepare(self.case, self.si)

        def rejects(exit_code, code, stage):
            original = self.case.read_bytes()
            requirements = self.si.read_bytes()
            cli = self.prepare(self.case, flag, self.si)
            self.assertEqual(cli.returncode, exit_code, cli.stderr)
            self.assertEqual(cli.stdout, b"")
            self.assertIn(stage, cli.stderr)
            checked = uvlas.prepare(self.case, si_requirements=self.si)
            self.assertFalse(checked.ok)
            self.assertEqual(checked.failure.code, code)
            self.assertEqual(checked.failure.operation, uvlas.Operation.PrepareModel)
            self.assertEqual(cli.stderr.rstrip(), b"prepare: " + checked.diagnostic.encode())
            self.assertEqual(self.case.read_bytes(), original)
            self.assertEqual(self.si.read_bytes(), requirements)
            self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

        document = json.loads(self.si.read_bytes())
        document["source_sha256"] = "0" * 64
        self.si.write_bytes(encode(document))
        rejects(2, uvlas.FailureCode.InvalidInput, b"SI requirements")

        case = flat_input(0)
        case["resources"]["maximum_memory_bytes"] = 8 << 20
        self.inputs(case)
        rejects(5, uvlas.FailureCode.ResourceExceeded, b"flat reference")

        # A repeated matrix row is valid JSON/schema but not a right-handed frame.
        case = flat_input(0)
        case["model"]["geometry"][0]["frame"]["rotation"][1] = [1, 0, 0]
        self.inputs(case)
        self.assertEqual(
            subprocess.run(
                [CLI, "validate", self.case], capture_output=True, check=False, timeout=15
            ).returncode,
            0,
        )
        rejects(3, uvlas.FailureCode.GeometryInvalid, b"flat reference")

    def test_prepare_reference(self):
        # Neither preparation nor input validation enters the Newton iteration.
        self.inputs(flat_input(0))
        original = self.case.read_bytes()
        requirements = self.si.read_bytes()
        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(self.prepare, self.case, "--si-requirements", self.si)
            checked = uvlas.prepare(self.case, si_requirements=self.si)
            cli = child.result()
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertEqual(cli.stdout.rstrip(), b"Case preparation succeeded.")
        self.assertEqual(cli.stderr, b"")
        self.assertTrue(checked.ok, checked.diagnostic)
        self.assertIsNone(checked.value)
        self.assertEqual(self.case.read_bytes(), original)
        self.assertEqual(self.si.read_bytes(), requirements)
        self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

    def test_inputs(self):
        self.inputs(flat_input(0))
        flag = "--si-requirements"
        for args in (
            (),
            (self.case,),
            (self.case, flag),
            (self.case, flag, self.si, flag, self.si),
            (flag, flag, self.si),
            (self.case, flag, flag),
        ):
            rejected = self.invoke(*args)
            self.assertEqual(rejected.returncode, 2)
            self.assertIn(b"Usage:", rejected.stderr)
        with self.assertRaises(TypeError):
            uvlas.run(self.case)
        with self.assertRaises(TypeError):
            uvlas.run(self.case, self.si)
        document = json.loads(self.si.read_bytes())
        document["source_sha256"] = "0" * 64
        self.si.write_bytes(encode(document))
        rejected = self.invoke(self.case, flag, self.si)
        self.assertEqual(rejected.returncode, 2, rejected.stderr)
        result = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(result.ok)
        self.assertEqual(result.failure.operation, uvlas.Operation.PrepareModel)
        self.assertEqual(rejected.stderr.rstrip(), b"run: " + result.diagnostic.encode())
        self.assertFalse(self.output.exists())
        case = flat_input(0)
        case["output"]["checkpoint"] = {
            "kind": "on",
            "directory": "saved",
            "every_steps": 1,
            "retain": 1,
        }
        self.inputs(case)
        self.assertEqual(self.invoke(self.case, flag, self.si).returncode, 2)
        refused = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(refused.ok)
        self.assertEqual(refused.failure.code, uvlas.FailureCode.Unsupported)
        self.assertEqual(set(self.root.iterdir()), {self.case, self.si})

    def check_run(self, iterations):
        self.inputs(flat_input(iterations))
        original = self.case.read_bytes()
        request_bytes = self.si.read_bytes()
        files = {"status.json", "provenance.json", "resolved-case.json"}
        if iterations:
            files.add("observations.csv")
        cli_root = self.root / "cli"
        cli_root.mkdir()
        cli_case = cli_root / self.case.name
        cli_case.write_bytes(original)
        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(self.invoke, cli_case, "--si-requirements", self.si)
            result = uvlas.run(self.case, si_requirements=self.si)
            cli = child.result()
        self.assertEqual(cli_case.read_bytes(), original)
        self.assertEqual(cli.returncode, 0 if iterations else 5, cli.stderr)
        self.assertEqual(cli.stdout, b"")
        initial = {p.name: p.read_bytes() for p in (cli_root / "results").iterdir()}
        self.assertEqual(set(initial), files)
        status = json.loads(initial["status.json"])
        self.assertEqual(status["completed"], bool(iterations))
        self.assertEqual(status["exit_code"], cli.returncode)
        self.assertEqual(
            status["provenance_sha256"], hashlib.sha256(initial["provenance.json"]).hexdigest()
        )
        provenance = json.loads(initial["provenance.json"])
        self.assertEqual(
            provenance["original_case"]["sha256"], hashlib.sha256(original).hexdigest()
        )
        self.assertEqual(
            provenance["resolved_case_sha256"],
            hashlib.sha256(initial["resolved-case.json"]).hexdigest(),
        )
        self.assertEqual(result.ok, bool(iterations), result.diagnostic)
        self.assertEqual(initial, {p.name: p.read_bytes() for p in self.output.iterdir()})
        self.assertEqual(self.case.read_bytes(), original)
        self.assertEqual(self.si.read_bytes(), request_bytes)
        self.assertEqual(uvlas.inspect_result(self.output).value, initial["status.json"])
        if not iterations:
            self.assertEqual(result.failure.code, uvlas.FailureCode.ResourceExceeded)
            self.assertEqual(result.failure.operation, uvlas.Operation.LinearizeEquilibrium)
            self.assertEqual(status["failure"]["code"], "ResourceExceeded")
            self.assertIsNone(status["last_accepted"])
            self.assertEqual(self.invoke(self.case, "--si-requirements", self.si).returncode, 6)
            self.assertEqual(initial, {p.name: p.read_bytes() for p in self.output.iterdir()})
            return
        self.assertIsNone(status["failure"])
        owned = result.value
        del result
        self.output.rename(self.root / "python")
        self.assertEqual(owned, initial["status.json"])
        rows = list(csv.DictReader(initial["observations.csv"].decode().splitlines()))
        self.assertEqual(len(rows), 3)
        for axis, row in enumerate(rows):
            self.assertEqual(row["quantity"], "displacement")
            self.assertEqual(row["component"], str(axis))
            self.assertEqual(row["unit"], "m")
            self.assertEqual(row["representation"], "two_word")
            for key in (
                "value_hi",
                "value_lo",
                "radius",
                "time_hi_s",
                "time_lo_s",
                "checkpoint",
                "segment",
            ):
                self.assertEqual(row[key], "0")

    def inspect(self, *args, stdout=subprocess.PIPE):
        return subprocess.run(
            [CLI, "inspect", self.output, *args],
            stdout=stdout,
            stderr=subprocess.PIPE,
            check=False,
            timeout=90,
        )

    def test_inspection(self):
        # The run reaches a real execution limit before its first Newton
        # correction. Its status, provenance and ledger must still be readable.
        self.inputs(flat_input(0))
        run = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(run.ok)
        self.assertEqual(run.failure.code, uvlas.FailureCode.ResourceExceeded)
        status = self.output / "status.json"
        provenance = self.output / "provenance.json"
        resolved = self.output / "resolved-case.json"
        selected = (
            (status, (), {}),
            (provenance, ("--provenance",), {"provenance": True}),
            (resolved, ("--resolved-case",), {"resolved_case": True}),
        )
        self.assertEqual(json.loads(status.read_bytes())["exit_code"], 5)
        snapshots = []
        for path, args, selector in selected:
            wanted = path.read_bytes()
            cli = self.inspect(*args)
            self.assertEqual(cli.returncode, 0, cli.stderr)
            self.assertEqual(cli.stdout, wanted)
            reply = uvlas.inspect_result(self.output, **selector)
            self.assertTrue(reply.ok)
            self.assertEqual(reply.value, wanted)
            snapshots.append((reply.value, wanted))
        for target in (provenance, resolved):
            original = target.read_bytes()
            target.write_bytes(original + b" ")
            for _, args, selector in selected:
                cli = self.inspect(*args)
                self.assertEqual(cli.returncode, 6, cli.stderr)
                self.assertEqual(cli.stdout, b"")
                reply = uvlas.inspect_result(self.output, **selector)
                self.assertFalse(reply.ok)
                self.assertEqual(reply.failure.code, uvlas.FailureCode.InvalidInput)
            target.write_bytes(original)
        self.output.rename(self.root / "moved")
        for owned, wanted in snapshots:
            self.assertEqual(owned, wanted)

    def test_inspection_capacity(self):
        self.inputs(flat_input(0))
        result = uvlas.run(self.case, si_requirements=self.si)
        self.assertFalse(result.ok)
        self.assertEqual(result.failure.code, uvlas.FailureCode.ResourceExceeded)
        status = self.output / "status.json"
        provenance = self.output / "provenance.json"
        resolved = self.output / "resolved-case.json"
        # Grow the JSON by adding trailing whitespace only. Recompute the
        # metadata chain independently, without materialising a second ledger.
        limit = 256 << 20
        remaining = limit - resolved.stat().st_size
        self.assertGreater(remaining, 0)
        with resolved.open("ab") as stream:
            block = b" " * (1 << 20)
            while remaining:
                remaining -= stream.write(block[:remaining])
        self.assertEqual(resolved.stat().st_size, limit)
        with resolved.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        metadata = json.loads(provenance.read_bytes())
        metadata["resolved_case_sha256"] = digest
        provenance.write_bytes(encode(metadata))
        summary = json.loads(status.read_bytes())
        summary["provenance_sha256"] = hashlib.sha256(provenance.read_bytes()).hexdigest()
        status.write_bytes(encode(summary))
        with tempfile.TemporaryFile() as captured:
            cli = self.inspect("--resolved-case", stdout=captured)
            self.assertEqual(cli.returncode, 0, cli.stderr)
            self.assertEqual(captured.tell(), limit)
            captured.seek(0)
            self.assertEqual(hashlib.file_digest(captured, "sha256").hexdigest(), digest)
        owned = uvlas.inspect_result(self.output, resolved_case=True)
        self.assertTrue(owned.ok)
        with resolved.open("ab") as stream:
            stream.write(b" ")
        self.assertEqual(len(owned.value), limit)
        self.assertEqual(hashlib.sha256(owned.value).hexdigest(), digest)
        del owned
        cli = self.inspect()
        self.assertEqual(cli.returncode, 5, cli.stderr)
        self.assertEqual(cli.stdout, b"")
        reply = uvlas.inspect_result(self.output)
        self.assertFalse(reply.ok)
        self.assertEqual(reply.failure.code, uvlas.FailureCode.ResourceExceeded)

    @unittest.skipUnless(CLI.stem == "uvlas_test_resume_cli", "requires both fixture writers")
    def test_public_resume(self):
        # Four fresh processes initially: CLI and Python for both uninterrupted
        # execution and capture. Each receiver starts only after its writer exits.
        case = flat_input(1)
        case["resources"]["checkpoint_temporary_bytes"] = 1 << 20
        self.inputs(case)
        original = self.case.read_bytes()
        documents = self.si.read_bytes()
        worker = Path(__file__).with_name("static_resume_worker.py")
        roles = ("cli", "python")

        def invoke(role, action, folder, exhausted=False):
            if role == "cli":
                args = [CLI, action]
                if action == "save":
                    args = [CLI, "fixture-initial-system"]
                elif action == "resume":
                    args.extend(
                        [
                            "checkpoint-7",
                            "--case",
                            "case.json",
                            "--si-requirements",
                            "requests.json",
                        ]
                    )
                else:
                    args.extend(["case.json", "--si-requirements", "requests.json"])
            else:
                args = [sys.executable, "-I", worker, Path(uvlas.__file__).parent, action]
            reply = subprocess.run(args, cwd=folder, capture_output=True, timeout=3600, check=False)
            self.assertEqual(reply.returncode, 5 if exhausted else 0, reply.stderr)
            output = folder / "results"
            if exhausted:
                self.assertIn(b"checkpoint admission", reply.stderr)
            if exhausted or action == "save":
                self.assertFalse(output.exists())
            elif role == "python":
                self.assertEqual(reply.stdout, (output / "status.json").read_bytes())
            else:
                self.assertEqual(reply.stdout, b"")

        def trial(role, action):
            folder = self.root / f"{role}-{action}"
            folder.mkdir()
            source = folder / "case.json"
            request = folder / "requests.json"
            source.write_bytes(original)
            request.write_bytes(documents)
            invoke(role, action, folder)
            self.assertEqual(source.read_bytes(), original)
            self.assertEqual(request.read_bytes(), documents)
            if action == "save":
                folder = folder.rename(self.root / f"{role}-relocated")
                checkpoint = folder / "checkpoint-7"
                before = {p.name: p.read_bytes() for p in checkpoint.iterdir()}
                limit, elapsed, iterations, consumed = struct.unpack(
                    "<4Q", before["chunk-resume-budget-v1.bin"]
                )
                self.assertEqual((limit, iterations, consumed), (7_200_000_000_000, 1, 1))
                self.assertTrue(0 < elapsed < limit)
                source = folder / "case.json"
                request = folder / "requests.json"
                # Exercise both cumulative limits without changing the checkpoint.
                wall = min(1, elapsed / 1_000_000_000)
                for field, value in (
                    ("maximum_total_iterations", 0),
                    ("maximum_wall_seconds", wall),
                ):
                    adjusted = json.loads(original)
                    adjusted["resources"][field] = value
                    source.write_bytes(encode(adjusted))
                    request.write_bytes(encode(requests(source)))
                    invoke(role, "resume", folder, exhausted=True)
                    self.assertEqual(before, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
                source.write_bytes(original)
                reordered = json.loads(documents)
                reordered["quantities"].reverse()
                request.write_bytes(encode(reordered))
                invoke(role, "resume", folder)
                self.assertEqual(before, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
                self.assertEqual(source.read_bytes(), original)
                self.assertEqual(request.read_bytes(), encode(reordered))
            return {p.name: p.read_bytes() for p in (folder / "results").iterdir()}

        with ThreadPoolExecutor(max_workers=4) as pool:
            tasks = {
                (role, action): pool.submit(trial, role, action)
                for role in roles
                for action in ("run", "save")
            }
            outputs = {key: task.result() for key, task in tasks.items()}
        continuous = outputs["cli", "run"]
        self.assertEqual(continuous, outputs["python", "run"])
        self.assertTrue(json.loads(continuous["status.json"])["completed"])
        csv_data = continuous["observations.csv"]
        self.assertEqual(csv_data.count(b"0,0,0,0,1,"), 3)
        for row in csv.DictReader(csv_data.decode().splitlines()):
            self.assertEqual(row["quantity"], "displacement")
            for word in ("value_hi", "value_lo", "radius"):
                self.assertEqual(row[word], "0")
        expected = continuous | {"observations.csv": csv_data.replace(b"0,0,0,0,1,", b"0,0,7,0,1,")}
        for role in roles:
            self.assertEqual(outputs[role, "save"], expected)

    @unittest.skipUnless(PROBE, "requires the checkpoint application probe")
    def test_checkpoint_processes(self):
        case = flat_input(1)
        case["resources"]["checkpoint_temporary_bytes"] = 1 << 20
        self.inputs(case)
        source = self.root / "saving"
        source.mkdir()
        original = self.case.read_bytes()
        (source / "case.json").write_bytes(original)
        (source / "requests.json").write_bytes(self.si.read_bytes())

        def probe(stage, folder):
            subprocess.run([PROBE, f"[.flat-app-{stage}]"], cwd=folder, check=True, timeout=3600)

        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(probe, "save", source)
            cli = self.invoke(self.case, "--si-requirements", self.si)
            child.result()
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertFalse((source / "results").exists())
        target = source.rename(self.root / "relocated")
        checkpoint = target / "checkpoint-7"
        files = {p.name: p.read_bytes() for p in checkpoint.iterdir()}
        chunks = json.loads(files["manifest.json"])["chunks"]
        self.assertEqual(len(chunks), 7)
        for chunk in chunks:
            payload = files[f"chunk-{chunk['name']}.bin"]
            self.assertEqual(len(payload), chunk["bytes"])
            self.assertEqual(hashlib.sha256(payload).hexdigest(), chunk["sha256"])
        limit, elapsed, iterations, consumed = struct.unpack(
            "<4Q", files["chunk-resume-budget-v1.bin"]
        )
        self.assertEqual((limit, iterations, consumed), (7_200_000_000_000, 1, 1))
        self.assertTrue(0 < elapsed < limit)
        for word in ("hi", "lo"):
            self.assertEqual(
                struct.unpack("<216d", files[f"chunk-flat-rhs-{word}-v2.bin"]), (0,) * 216
            )

        baseline = self.output.rename(self.root / "continuous")
        with ThreadPoolExecutor(max_workers=1) as pool:
            child = pool.submit(probe, "resume", target)
            result = uvlas.run(self.case, si_requirements=self.si)
            child.result()
        self.assertTrue(result.ok, result.diagnostic)
        restored = target / "results"
        self.assertEqual(uvlas.inspect_result(restored).value, result.value)
        self.assertEqual(files, {p.name: p.read_bytes() for p in checkpoint.iterdir()})
        self.assertEqual((target / "case.json").read_bytes(), original)
        self.assertEqual((target / "requests.json").read_bytes(), self.si.read_bytes())
        for name in ("status.json", "provenance.json", "resolved-case.json"):
            expected = (baseline / name).read_bytes()
            self.assertEqual((self.output / name).read_bytes(), expected)
            self.assertEqual((restored / name).read_bytes(), expected)
        csv_data = (baseline / "observations.csv").read_bytes()
        self.assertEqual((self.output / "observations.csv").read_bytes(), csv_data)
        self.assertEqual(csv_data.count(b"0,0,0,0,1,"), 3)
        self.assertEqual(
            (restored / "observations.csv").read_bytes(),
            csv_data.replace(b"0,0,0,0,1,", b"0,0,7,0,1,"),
        )

    def test_exhausted(self):
        self.check_run(0)

    def test_equilibrium(self):
        self.check_run(1)


if __name__ == "__main__":
    unittest.main()
