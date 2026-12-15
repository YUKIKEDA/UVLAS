"""IO4-01/02/05: verify parity of the product CLI and Python file entries."""

from __future__ import annotations

import copy
import hashlib
import importlib
import json
import runpy
import struct
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal, localcontext
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv.pop(1)).resolve()))
CLI = Path(sys.argv.pop(1)).resolve()
EXAMPLE_PATH = Path(sys.argv.pop(1))
REPEAT_CHAIN = sys.argv[1:2] == ["--chain-after-interrupt"]
if REPEAT_CHAIN:
    if not sys.platform.startswith("linux"):
        raise RuntimeError("The signal test requires Linux")
    del sys.argv[1]
EXAMPLES = json.loads(EXAMPLE_PATH.read_text(encoding="utf-8"))
uvlas = importlib.import_module("_uvlas")


def cli(*args, directory=None):
    return subprocess.run(
        [str(CLI), *map(str, args)], cwd=directory, capture_output=True, timeout=10, check=False
    )


def json_bytes(value):
    return json.dumps(value, ensure_ascii=False).encode("utf-8")


def expected_dictionary_source(value):
    if isinstance(value, dict):
        members = [
            json.dumps(key, ensure_ascii=False) + ":" + expected_dictionary_source(item)
            for key, item in value.items()
        ]
        return "{" + ",".join(members) + "}"
    if isinstance(value, list):
        return "[" + ",".join(map(expected_dictionary_source, value)) + "]"
    if isinstance(value, Decimal):
        spelling = str(value).lower()
        return spelling if "." in spelling or "e" in spelling else spelling + ".0"
    if isinstance(value, float):
        number = Decimal(value)
        sign, digits, exponent = number.as_tuple()
        if exponent >= 0:
            return format(number, ".1f")
        return ("-" if sign else "") + "".join(map(str, digits)) + "e" + str(exponent)
    return json.dumps(value, ensure_ascii=False)


class CaseFileOperations(unittest.TestCase):
    def assert_failure(self, result, code):
        self.assertFalse(result.ok)
        self.assertEqual(result.failure.code, code)
        with self.assertRaises(ValueError):
            _ = result.value

    def test_validation_and_owned_identity_agree_at_the_file_entry(self):
        data = json_bytes(EXAMPLES["schema_examples"]["structural_static"]) + b"\r\n"
        with tempfile.TemporaryDirectory() as workspace:
            path = Path(workspace) / "検証 case.json"
            path.write_bytes(data)
            output = cli("validate", path.name, directory=workspace)
            self.assertEqual(output.returncode, 0, output.stderr)
            self.assertIn(b"Case validation succeeded.", output.stdout)
            loaded = uvlas.load_case(path)
            self.assertTrue(loaded.ok)
            parent = loaded.value
            del loaded
            self.assertEqual(parent.source_sha256, hashlib.sha256(data).digest())
            self.assertEqual(parent.source_byte_count, len(data))
            self.assertEqual(path.read_bytes(), data)
            del parent

            for malformed in (b'{"schema":', b'{"schema":"uvlas.case/1","schema":"uvlas.case/1"}'):
                with self.subTest(malformed=malformed):
                    path.write_bytes(malformed)
                    self.assertEqual(cli("validate", path).returncode, 2)
                    self.assert_failure(uvlas.load_case(path), uvlas.FailureCode.InvalidInput)

            path.write_bytes(b" " * (8 * 1024 * 1024 + 1))
            self.assertEqual(cli("validate", path).returncode, 5)
            self.assert_failure(uvlas.load_case(path), uvlas.FailureCode.ResourceExceeded)

    def test_original_case_and_exact_requirements_are_bound_before_recovery(self):
        # IO4-01, IO4-02, IO4-06, FD-08, FD-11, CS-03
        inputs = Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1"
        invalid = uvlas.FailureCode.InvalidInput
        unsupported = uvlas.FailureCode.Unsupported
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            checkpoint = root / "checkpoint-3"
            checkpoint.mkdir()
            requirements = root / "変換要求.json"
            case = inputs / "gmsh" / "case.json"
            args = ["resume", checkpoint, "--case", case, "--si-requirements", requirements]
            for command in (
                args[:2],
                args[:4],
                args + args[2:4],
                args + args[4:],
                args[:2] + args[4:],
            ):
                refusal = cli(*command)
                self.assertEqual(refusal.returncode, 2)
                self.assertIn(b"Usage:", refusal.stderr)
                self.assertFalse(refusal.stdout)
            with self.assertRaises(TypeError):
                uvlas.resume(checkpoint, case, requirements)
            with self.assertRaises(TypeError):
                uvlas.resume(checkpoint, case=case)
            with self.assertRaises(TypeError):
                uvlas.resume(checkpoint, si_requirements=requirements)

            def check(
                path, payload, code, stage, exit_code=2, *, operation=uvlas.Operation.Recover
            ):
                data = payload if isinstance(payload, bytes) else json_bytes(payload)
                requirements.write_bytes(data)
                output = cli(
                    "resume",
                    checkpoint.name,
                    "--case",
                    path.relative_to(root) if path.is_relative_to(root) else path,
                    "--si-requirements",
                    requirements.name,
                    directory=root,
                )
                self.assertEqual(output.returncode, exit_code, output.stderr)
                self.assertIn(stage, output.stderr)
                self.assertFalse(output.stdout)
                result = uvlas.resume(checkpoint, case=path, si_requirements=requirements)
                self.assert_failure(result, code)
                self.assertEqual(result.failure.operation, operation)
                self.assertEqual(output.stderr.rstrip(), b"resume: " + result.diagnostic.encode())
                self.assertEqual(requirements.read_bytes(), data)

            for kind in ("gmsh", "nastran", "parametric"):
                case = inputs / kind / "case.json"
                original = case.read_bytes()
                for child in case.parent.iterdir():
                    if child.is_file():
                        (root / child.name).write_bytes(b"decoy")
                document = json.loads(uvlas.si_catalog(uvlas.load_case(case).value).value)
                document["schema"] = "uvlas.si-requirements/1"
                for row in document["quantities"]:
                    row.update(si_scale="1", absolute="1e-25", relative="1e-25")
                check(
                    case, document, uvlas.FailureCode.CheckpointCorrupt, b"checkpoint admission", 6
                )
                document["quantities"].reverse()
                document["quantities"][0]["si_scale"] = {"numerator": "2", "denominator": "2"}
                check(
                    case, document, uvlas.FailureCode.CheckpointCorrupt, b"checkpoint admission", 6
                )
                self.assertEqual(case.read_bytes(), original)
            self.assertEqual(list(checkpoint.iterdir()), [])

            # Version framing is computed from the names, without a UVLAS writer.
            def frame(text):
                return struct.pack("<Q", len(text)) + text

            codec = hashlib.sha256(
                b"pg-flat-rhs-v2" + frame(b"flat-rhs-hi-v2") + frame(b"flat-rhs-lo-v2")
            ).digest()
            version = hashlib.sha256(
                frame(b"uvlas.checkpoint.fingerprint")
                + frame(b"version")
                + struct.pack("<QQ", 2, 3)
                + frame(b"container.schema")
                + frame(b"uvlas.checkpoint/1")
                + frame(b"pg-flat-rhs-v2")
                + frame(codec)
                + frame(b"resume.budget")
                + frame(b"resume-budget-v1")
            ).hexdigest()
            groups = dict.fromkeys(
                ("model", "basis", "material", "constraint", "algorithm", "precision", "version"),
                "0" * 64,
            )
            groups["version"] = version
            manifest = {
                "schema": "uvlas.checkpoint/1",
                "byte_order": "little",
                "fingerprints": groups,
            }
            for elapsed, iterations, code, exit_code in (
                (10, 1, uvlas.FailureCode.ResourceExceeded, 5),
                (11, 1, uvlas.FailureCode.CheckpointCorrupt, 6),
                (5, 0, uvlas.FailureCode.CheckpointCorrupt, 6),
            ):
                raw = struct.pack("<4Q", 10, elapsed, 20, iterations)
                manifest["chunks"] = [
                    {
                        "name": "resume-budget-v1",
                        "dtype": "u64",
                        "shape": [4],
                        "bytes": 32,
                        "sha256": hashlib.sha256(raw).hexdigest(),
                    }
                ]
                (checkpoint / "chunk-resume-budget-v1.bin").write_bytes(raw)
                (checkpoint / "manifest.json").write_bytes(json_bytes(manifest))
                before = {f.name: f.read_bytes() for f in checkpoint.iterdir()}
                check(case, document, code, b"checkpoint admission", exit_code)
                self.assertEqual(before, {f.name: f.read_bytes() for f in checkpoint.iterdir()})
            # A complete layout admits the container, but the second shell rules out replay.
            # Even this failure after admission must not publish a status or touch the Case.
            incompatible = json.loads(original)
            shells = incompatible["model"]["shells"]
            extra = copy.deepcopy(shells[0])
            extra.update(id="2", loads=[])
            extra["layers"][0]["id"] = "100"
            shells.append(extra)
            incompatible["observations"] = []
            incompatible["output"]["observations"]["observations"] = []
            copied = root / "unrelated"
            copied.mkdir()
            other = copied / "case.json"
            other.write_bytes(json_bytes(incompatible))
            request = json.loads(uvlas.si_catalog(uvlas.load_case(other).value).value)
            request["schema"] = "uvlas.si-requirements/1"
            for row in request["quantities"]:
                row.update(si_scale="1", absolute="1e-25", relative="1e-25")
            raw = struct.pack("<4Q", 10_000_000_000, 10, 20, 1)
            # Independently frame all seven vectors. Only the budget is decoded
            # before preparation. No dummy physics may reach a result directory.
            vectors = {
                "environment-build": ("u64", 3),
                "environment-pg-gram": ("u64", 31),
                "environment-runtime-images": ("u64", 26),
                "environment-thread-fp": ("u64", 5),
                "flat-rhs-hi-v2": ("f64", 216),
                "flat-rhs-lo-v2": ("f64", 216),
                "resume-budget-v1": ("u64", 4),
            }

            def install(layout, replacement=None):
                chunks = []
                for name, (dtype, count) in layout.items():
                    payload = raw if name == "resume-budget-v1" else bytes(8 * count)
                    if replacement and name in replacement:
                        payload = replacement[name]
                    chunks.append(
                        {
                            "name": name,
                            "dtype": dtype,
                            "shape": [count],
                            "bytes": len(payload),
                            "sha256": hashlib.sha256(payload).hexdigest(),
                        }
                    )
                    (checkpoint / f"chunk-{name}.bin").write_bytes(payload)
                manifest["chunks"] = chunks
                (checkpoint / "manifest.json").write_bytes(json_bytes(manifest))

            def corrupt():
                before = {f.name: f.read_bytes() for f in checkpoint.iterdir()}
                check(
                    other, request, uvlas.FailureCode.CheckpointCorrupt, b"checkpoint admission", 6
                )
                self.assertEqual(before, {f.name: f.read_bytes() for f in checkpoint.iterdir()})
                self.assertEqual(list(copied.iterdir()), [other])

            for name, (dtype, count) in vectors.items():
                with self.subTest(chunk=name):
                    install(vectors)
                    (checkpoint / f"chunk-{name}.bin").unlink()
                    install({key: value for key, value in vectors.items() if key != name})
                    corrupt()
                    install(vectors | {name: ("i64", count)})
                    corrupt()
                    install(vectors)
                    row = next(item for item in manifest["chunks"] if item["name"] == name)
                    row["shape"] = [count, 1]
                    (checkpoint / "manifest.json").write_bytes(json_bytes(manifest))
                    corrupt()
                    if name != "resume-budget-v1":
                        install(vectors | {name: (dtype, count - 1)})
                        corrupt()
            # Keep both planes synchronized and all manifest digests correct.
            # A single missing or superfluous coordinate breaks the XYZ layout.
            for rows in (215, 217):
                with self.subTest(rows=rows):
                    install(
                        vectors | {"flat-rhs-hi-v2": ("f64", rows), "flat-rhs-lo-v2": ("f64", rows)}
                    )
                    corrupt()
            # Rehash both planes. Exercise both signs and both quiet and signaling
            # NaNs without asking the host FPU to evaluate any nonfinite value.
            for name in ("flat-rhs-hi-v2", "flat-rhs-lo-v2"):
                for index, word in (
                    (0, 0x7FF0000000000000),
                    (71, 0xFFF0000000000000),
                    (144, 0x7FF8000000000001),
                    (215, 0xFFF0000000000001),
                ):
                    with self.subTest(chunk=name, word=hex(word)):
                        payload = bytearray(216 * 8)
                        struct.pack_into("<Q", payload, index * 8, word)
                        install(vectors, {name: payload})
                        corrupt()
            # Every finite normal exponent, maximal finite, negative zero and
            # the least subnormal reach the incompatible model after admission.
            finite = [float.fromhex(f"0x1.fffffffffffffp{e}") for e in range(-1022, 1024)]
            finite.extend([0.0, -0.0, float.fromhex("0x1p-1074")])
            self.assertEqual(len(finite), 2049)
            boundaries = {
                "flat-rhs-hi-v2": struct.pack("<2049d", *finite),
                "flat-rhs-lo-v2": struct.pack("<2049d", *(-x for x in finite)),
            }
            install(vectors | dict.fromkeys(boundaries, ("f64", 2049)), boundaries)
            check(other, request, unsupported, b"checkpoint recovery")
            # Even a properly declared and hashed eighth file is not part of this codec.
            with self.subTest(chunk="flat-rhs-lo-v1"):
                install(vectors | {"flat-rhs-lo-v1": ("f64", 216)})
                corrupt()
            (checkpoint / "chunk-flat-rhs-lo-v1.bin").unlink()
            install(vectors)
            before = {f.name: f.read_bytes() for f in checkpoint.iterdir()}
            # Admission pins the actual source. Do not publish under it, even
            # if the Case itself lives there. A sibling named similarly is valid.
            notes = checkpoint / "notes"
            sibling = root / (checkpoint.name + "0")
            notes.mkdir()
            sibling.mkdir()
            for base, target, collision in (
                (root, f"{checkpoint.name}/chunk-extra.bin", True),
                (root, f"{checkpoint.name}/notes/results", True),
                (notes, "results", True),
                (root, f"{sibling.name}/results", False),
            ):
                with self.subTest(base=base, target=target):
                    control = base / "probe.json"
                    data = copy.deepcopy(incompatible)
                    data["output"]["directory"] = target
                    encoded = json_bytes(data)
                    control.write_bytes(encoded)
                    matching = request | {
                        "source_byte_count": len(encoded),
                        "source_sha256": hashlib.sha256(encoded).hexdigest(),
                    }
                    if collision:
                        check(
                            control,
                            matching,
                            uvlas.FailureCode.InvalidInput,
                            b"result publication",
                            6,
                            operation=uvlas.Operation.WriteResults,
                        )
                    else:
                        check(control, matching, unsupported, b"checkpoint recovery")
                    self.assertEqual(control.read_bytes(), encoded)
                    self.assertFalse((base / target).exists())
                control.unlink()
            notes.rmdir()
            sibling.rmdir()
            self.assertEqual(before, {f.name: f.read_bytes() for f in checkpoint.iterdir()})
            if sys.platform.startswith("linux"):
                signals = runpy.run_path(str(Path(__file__).with_name("interrupt_cli.py")))
                interrupt = signals["interrupt"]
                plate = root / "plate"
                plate.mkdir()
                ready = plate / "case.json"
                # Match the static solve fixture so resource admission cannot preempt SIGINT.
                adjusted = original.replace(
                    b'"maximum_memory_bytes":67108864', b'"maximum_memory_bytes":1099511627776', 1
                )
                self.assertNotEqual(adjusted, original)
                ready.write_bytes(adjusted)
                (plate / "observations.json").write_bytes(
                    (case.parent / "observations.json").read_bytes()
                )
                configuration = document | {
                    "source_sha256": hashlib.sha256(adjusted).hexdigest(),
                    "source_byte_count": len(adjusted),
                }
                requirements.write_bytes(json_bytes(configuration))
                for command in ("prepare", "run", "resume"):
                    with self.subTest(command=command):
                        interrupt(
                            self,
                            CLI,
                            root,
                            command,
                            case=ready,
                            requirements=requirements,
                            checkpoint=checkpoint if command == "resume" else None,
                        )
                signals["interrupt_python"](
                    self,
                    Path(uvlas.__file__).parent,
                    root,
                    case=ready,
                    requirements=requirements,
                    checkpoint=checkpoint,
                    repeat_cli=CLI if REPEAT_CHAIN else None,
                )
            check(other, request, unsupported, b"checkpoint recovery")
            self.assertEqual(list(copied.iterdir()), [other])
            self.assertEqual(other.read_bytes(), json_bytes(incompatible))
            self.assertFalse((root / "results").exists())
            self.assertEqual(before, {f.name: f.read_bytes() for f in checkpoint.iterdir()})
            incompatible["output"]["observations"]["every_steps"] = 2
            other.write_bytes(json_bytes(incompatible))
            request["source_byte_count"] = len(other.read_bytes())
            request["source_sha256"] = hashlib.sha256(other.read_bytes()).hexdigest()
            check(other, request, unsupported, b"static output policy")
            self.assertEqual(list(copied.iterdir()), [other])
            self.assertEqual(before, {f.name: f.read_bytes() for f in checkpoint.iterdir()})
            groups["version"] = "0" * 64
            (checkpoint / "manifest.json").write_bytes(json_bytes(manifest))
            check(
                case, document, uvlas.FailureCode.CheckpointIncompatible, b"checkpoint admission", 6
            )
            row = document["quantities"][0]
            for field, wrong in (
                ("si_scale", "0"),
                ("absolute", "-1e-6"),
                ("relative", 0),
                ("si_scale", "01"),
                ("si_scale", "+1"),
                ("absolute", "1."),
                ("absolute", ".5"),
                ("relative", {"numerator": "1", "denominator": "0"}),
                ("relative", {"numerator": "01", "denominator": "2"}),
                ("relative", {"numerator": "1", "denominator": "02"}),
                ("path", "/nonexistent"),
                ("dimension", [1, 1, 1, 1]),
                ("dimension", [32768, 0, 0, 0]),
            ):
                with self.subTest(field=field, wrong=wrong):
                    modified = copy.deepcopy(document)
                    modified["quantities"][0][field] = wrong
                    check(case, modified, invalid, b"SI requirements")
            for payload in (
                {**document, "unknown": True},
                {**document, "source_sha256": "0" * 64},
                {**document, "source_byte_count": len(original) + 1},
                {**document, "quantities": document["quantities"][1:]},
                {**document, "quantities": [row, row, *document["quantities"][2:]]},
                b'{"schema":null,' + json_bytes(document)[1:],
                b"\xef\xbb\xbf" + json_bytes(document),
            ):
                check(case, payload, invalid, b"SI requirements")
            check(
                case,
                {**document, "schema": "uvlas.si-requirements/2"},
                unsupported,
                b"SI requirements",
            )
            check(case, b" " * 1_000_001, uvlas.FailureCode.ResourceExceeded, b"SI requirements", 5)
            old = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
            old["restart"] = copy.deepcopy(EXAMPLES["fragments"]["Restart"])
            old["restart"]["directory"] = "checkpoint-1"
            path = root / "old.json"
            path.write_bytes(json_bytes(old))
            check(path, document, invalid, b"/restart")

    def test_si_requirement_diagnostics_follow_source_rows(self):
        # IO4-01, IO4-02, FD-10: the rows are deliberately out of catalog order.
        case = (
            Path(__file__).resolve().parents[1]
            / "io/fixtures/r05-dead-traction-v1/parametric/case.json"
        )
        source = case.read_bytes()
        request = json.loads(uvlas.si_catalog(uvlas.load_case(case).value).value)
        request["schema"] = "uvlas.si-requirements/1"
        request["quantities"].reverse()
        for row in request["quantities"]:
            row.update(si_scale="1", absolute="1e-25", relative="1e-25")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            requirements = root / "requirements.json"
            checkpoint = root / "checkpoint-1"
            checkpoint.mkdir()

            def reject(document, location):
                wire = json_bytes(document)
                requirements.write_bytes(wire)
                diagnostic = "SI requirements at " + location
                for action in ("prepare", "run", "resume"):
                    with self.subTest(action=action, location=location):
                        args = [checkpoint, "--case", case] if action == "resume" else [case]
                        result = cli(action, *args, "--si-requirements", requirements)
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stderr.rstrip(), f"{action}: {diagnostic}".encode())
                        if action == "resume":
                            reply = uvlas.resume(
                                checkpoint, case=case, si_requirements=requirements
                            )
                        else:
                            reply = getattr(uvlas, action)(case, si_requirements=requirements)
                        self.assert_failure(reply, uvlas.FailureCode.InvalidInput)
                        self.assertEqual(reply.diagnostic, diagnostic)
                self.assertEqual(requirements.read_bytes(), wire)
                self.assertEqual(case.read_bytes(), source)
                self.assertEqual(list(checkpoint.iterdir()), [])

            expected = request["quantities"][2]["path"]
            for key in ("path", "dimension", "si_scale", "absolute", "relative"):
                malformed = copy.deepcopy(request)
                del malformed["quantities"][2][key]
                suffix = "" if key == "path" else " Case " + expected
                reject(malformed, f"/quantities/2/{key}" + suffix)
            malformed = copy.deepcopy(request)
            malformed["quantities"][2]["unknown"] = 0
            reject(malformed, "/quantities/2 Case " + expected)
            malformed = copy.deepcopy(request)
            malformed["quantities"][2]["path"] = "/unknown"
            reject(malformed, "/quantities/2/path Case " + expected)
            malformed["quantities"][4]["path"] = "/another"
            reject(malformed, "/quantities/2/path")
            malformed = copy.deepcopy(request)
            duplicate = request["quantities"][0]["path"]
            malformed["quantities"][2]["path"] = duplicate
            reject(malformed, "/quantities/2/path Case " + duplicate)

    def test_nastran_chain_section_dimensions_and_sources(self):
        # IO4-03, FD-04. Rotation gradients each introduce an extra length in K6.
        fixture = Path(__file__).resolve().parents[1] / "io/fixtures/nastran-weld-v1"
        case = fixture / "case.json"
        mounted = uvlas.load_case(case)
        self.assertTrue(mounted.ok)
        catalog = cli("si-catalog", case)
        self.assertEqual(catalog.returncode, 0, catalog.stderr)
        self.assertEqual(uvlas.si_catalog(mounted.value).value, catalog.stdout)
        document = json.loads(catalog.stdout)
        self.assertEqual(document["source_sha256"], hashlib.sha256(case.read_bytes()).hexdigest())
        dimensions = {row["path"]: row["dimension"] for row in document["quantities"]}
        self.assertEqual(len(dimensions), len(document["quantities"]))
        for beam in range(4):
            prefix = f"/model/beams/{beam}/section/"
            expected = {"line_density": [-1, 1, 0, 0]}
            for i in range(3):
                expected[f"center/{i}"] = [1, 0, 0, 0]
                for j in range(3):
                    expected[f"inertia/{i}/{j}"] = [1, 1, 0, 0]
            for i in range(2):
                expected[f"envelope/{i}"] = [1, 0, 0, 0]
            for i in range(6):
                for j in range(6):
                    expected[f"stiffness/{i}/{j}"] = [1 + (i >= 3) + (j >= 3), 1, -2, 0]
            actual = {
                path.removeprefix(prefix): value
                for path, value in dimensions.items()
                if path.startswith(prefix)
            }
            self.assertEqual(actual, expected)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            target = root / "case.json"
            target.write_bytes(case.read_bytes())
            for changed in ("chain.bdf", "chain.json"):
                with self.subTest(changed=changed):
                    for name in ("chain.bdf", "chain.json"):
                        data = (fixture / name).read_bytes()
                        (root / name).write_bytes(data + (b"\n" if name == changed else b""))
                    self.assertNotEqual(cli("validate", target).returncode, 0)
                    self.assertFalse(uvlas.load_case(target).ok)

    def test_si_catalog_agrees_with_independent_r05_declarations(self):
        # IO4-01, FD-10. No product code supplies the expected dimensions.
        project = Path(__file__).resolve().parents[2]
        inputs = project / "tests/io/fixtures/r05-dead-traction-v1"
        oracle = project / "docs/verification/IM-06/r05-si-requirements-v1/reference.py"
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            runpy.run_path(str(oracle))["generate"](inputs, root / "reference")
            for kind, count in (("parametric", 273), ("gmsh", 275), ("nastran", 273)):
                with self.subTest(kind=kind):
                    case_path = inputs / kind / "case.json"
                    expected = (root / "reference" / kind / "catalog.json").read_bytes()
                    output = cli("si-catalog", case_path)
                    self.assertEqual(output.returncode, 0, output.stderr)
                    self.assertEqual(output.stdout, expected)
                    self.assertEqual(output.stderr, b"")
                    self.assertTrue(expected.endswith(b"]}"))
                    loaded = uvlas.load_case(case_path)
                    self.assertTrue(loaded.ok)
                    result = uvlas.si_catalog(loaded.value)
                    self.assertTrue(result.ok)
                    self.assertIsInstance(result.value, bytes)
                    self.assertEqual(result.value, expected)
                    reference = json.loads(expected)
                    self.assertEqual(len(reference["quantities"]), count)
                    self.assertEqual(reference["schema"], "uvlas.si-catalog/1")
                    manifest = json.loads(case_path.read_bytes(), parse_float=Decimal)
                    encoded = expected_dictionary_source(manifest).encode("utf-8")
                    snapshot = uvlas.case_from_dict(manifest, reference_root=case_path.parent)
                    self.assertTrue(snapshot.ok)
                    reference["source_byte_count"] = len(encoded)
                    reference["source_sha256"] = hashlib.sha256(encoded).hexdigest()
                    compact = json.dumps(reference, separators=(",", ":")).encode()
                    self.assertEqual(uvlas.si_catalog(snapshot.value).value, compact)
                    reversed_case = dict(reversed(tuple(manifest.items())))
                    alternate = uvlas.case_from_dict(reversed_case, reference_root=case_path.parent)
                    self.assertTrue(alternate.ok)
                    changed = json.loads(uvlas.si_catalog(alternate.value).value)
                    reordered = expected_dictionary_source(reversed_case).encode("utf-8")
                    self.assertEqual(
                        changed["source_sha256"], hashlib.sha256(reordered).hexdigest()
                    )
                    self.assertNotEqual(changed["source_sha256"], reference["source_sha256"])
                    self.assertCountEqual(changed["quantities"], reference["quantities"])
                    manifest.clear()
                    self.assertEqual(uvlas.si_catalog(snapshot.value).value, compact)
                    self.assertEqual(uvlas.si_catalog(loaded.value).value, expected)

    def test_si_catalog_follows_reaction_column_names_and_preserves_source(self):
        # IO4-01, FD-09. A wrench file selects its own columns, unlike the budget.
        inputs = Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1/parametric"
        case = json.loads((inputs / "case.json").read_bytes(), parse_float=Decimal)
        reference = json.loads((inputs / "observations.json").read_bytes(), parse_float=Decimal)
        measured = reference["observations"][1]
        by_name = {row["name"]: row for row in measured["components"]}
        request = case["observations"][1]["comparison"]["reference"]
        prefix = "/observations/1/comparison/reference/uncertainty/"
        force, moment = [1, 1, -2, 0], [2, 1, -2, 0]
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            target = root / "case.json"
            external = root / "observations.json"
            for names in (["Mz"], ["My", "Fz"], ["Mx", "Mz", "My", "Fy", "Fz", "Fx"]):
                with self.subTest(names=names):
                    request.update(columns=names, uncertainty=[0] * len(names))
                    measured["components"] = [by_name[name] for name in reversed(names)]
                    data = expected_dictionary_source(reference).encode("utf-8")
                    external.write_bytes(data)
                    for observation in case["observations"]:
                        source = observation["comparison"]["reference"]["source"]
                        source["sha256"] = hashlib.sha256(data).hexdigest()
                    wire = expected_dictionary_source(case).encode("utf-8")
                    target.write_bytes(wire)
                    output = cli("si-catalog", target)
                    self.assertEqual(output.returncode, 0, output.stderr)
                    saved = uvlas.load_case(target).value
                    try:
                        copied = uvlas.si_catalog(
                            uvlas.case_from_dict(case, reference_root=root).value
                        )
                        self.assertEqual(copied.value, output.stdout)
                        document = json.loads(output.stdout)
                        dimensions = {
                            row["path"]: row["dimension"] for row in document["quantities"]
                        }
                        for index, name in enumerate(names):
                            self.assertEqual(
                                dimensions[prefix + str(index)],
                                moment if name.startswith("M") else force,
                            )
                        self.assertEqual(dimensions["/observations/1/budget/scale/0"], force)
                        self.assertEqual(dimensions["/observations/1/budget/scale/3"], moment)
                        target.write_bytes(wire + b" ")
                        changed = json.loads(cli("si-catalog", target).stdout)
                        self.assertEqual(changed["source_byte_count"], len(wire) + 1)
                        self.assertEqual(
                            changed["source_sha256"], hashlib.sha256(wire + b" ").hexdigest()
                        )
                        self.assertEqual(changed["quantities"], document["quantities"])
                        external.write_bytes(data + b" ")
                        refused = cli("si-catalog", target)
                        self.assertEqual(refused.returncode, 2)
                        self.assertEqual(refused.stdout, b"")
                        self.assert_failure(uvlas.load_case(target), uvlas.FailureCode.InvalidInput)
                        self.assertEqual(uvlas.si_catalog(saved).value, output.stdout)
                    finally:
                        del saved
            for args in ((), (target, "extra")):
                invalid = cli("si-catalog", *args)
                self.assertEqual(invalid.returncode, 2)
                self.assertEqual(invalid.stdout, b"")
            with self.assertRaises(TypeError):
                uvlas.si_catalog(None)

    def test_restart_admission_and_path_limits(self):
        # FD-08, IO4-01/02/06. The schema fragment need not name a completed checkpoint.
        case = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
        case["restart"] = copy.deepcopy(EXAMPLES["fragments"]["Restart"])
        leaf = "checkpoint-17"
        boundary = "根" * 1360 + "a" * (4096 - 4080 - 1 - len(leaf)) + "/" + leaf
        self.assertEqual(len(boundary.encode()), 4096)
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            path = root / "case.json"
            for directory, code in (
                ("saved/./discard/../" + leaf, 0),
                (r"saved\checkpoint-0", 0),
                ("checkpoint-18446744073709551615", 0),
                ("checkpoint-18446744073709551616", 2),
                ("saved/checkpoint-017", 2),
                ("saved/../../" + leaf, 2),
                ("/" + leaf, 2),
                ("C:" + leaf, 2),
                ("saved:stream/" + leaf, 2),
                (leaf + "/", 2),
                ("a/" * 127 + leaf, 0),
                ("a/" * 128 + leaf, 5),
                (boundary, 0),
                ("a" + boundary, 5),
            ):
                with self.subTest(directory=directory):
                    case["restart"]["directory"] = directory
                    wire = json_bytes(case)
                    path.write_bytes(wire)
                    result = cli("validate", path)
                    self.assertEqual(result.returncode, code, result.stderr)
                    if code:
                        self.assertIn(b"/restart/directory", result.stderr)
                    for checked in (uvlas.load_case(path), uvlas.case_from_dict(case, root)):
                        if not code:
                            self.assertTrue(checked.ok)
                        else:
                            expected = (
                                uvlas.FailureCode.InvalidInput
                                if code == 2
                                else uvlas.FailureCode.ResourceExceeded
                            )
                            self.assert_failure(checked, expected)
                            self.assertEqual(
                                checked.failure.operation, uvlas.Operation.PrepareModel
                            )
                    del checked
                    self.assertEqual(path.read_bytes(), wire)
                    self.assert_failure(uvlas.case_from_dict(case), uvlas.FailureCode.InvalidInput)
            self.assertEqual(list(root.iterdir()), [path])

    def check_restart_origin(self, original, root, external):
        case = copy.deepcopy(original)
        case["restart"] = copy.deepcopy(EXAMPLES["fragments"]["Restart"])
        case["restart"]["directory"] = "saved/../checkpoint-17"
        for observation in case["observations"]:
            observation["comparison"]["reference"] = {"kind": "none"}
        wire = expected_dictionary_source(case).encode("utf-8")
        decoy = root / external["kind"]
        decoy.mkdir()
        path = root / "restart.json"
        path.write_bytes(wire)
        (decoy / path.name).write_bytes(wire)
        for role in ("mesh", "deck", "sidecar"):
            if role in external:
                name = external[role]["path"]
                data = (root / name).read_bytes()
                (decoy / name).write_bytes(data if role == "sidecar" else data + b" ")
        self.assertEqual(cli("validate", path, directory=decoy).returncode, 0)
        self.assertFalse((root / "checkpoint-17").exists())
        for result in (uvlas.load_case(path), uvlas.case_from_dict(case, root)):
            self.assertTrue(result.ok)
            self.assertEqual(result.value.source_sha256, hashlib.sha256(wire).digest())
            self.assertEqual(result.value.source_byte_count, len(wire))
        del result
        wrong = decoy / path.name
        rejected = cli("validate", wrong, directory=root)
        self.assertEqual(rejected.returncode, 2)
        self.assertIn(b"SHA-256 mismatch", rejected.stderr)
        self.assert_failure(uvlas.load_case(wrong), uvlas.FailureCode.InvalidInput)
        self.assert_failure(uvlas.case_from_dict(case, decoy), uvlas.FailureCode.InvalidInput)
        self.assert_failure(uvlas.case_from_dict(case), uvlas.FailureCode.InvalidInput)
        self.assertTrue(uvlas.case_from_dict(case, root).ok)

    def test_weld_endpoints_on_file_and_dictionary_routes(self):
        case = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
        model = case["model"]
        fragments = EXAMPLES["fragments"]
        model["beams"] = [fragments["Beam"], dict(fragments["Beam"], id="2")]
        model["masses"] = [fragments["Mass.rigid"]]
        scales = case["numerics"]["scales"]
        scales[-1]["constraint"]["orientation"] = {"kind": "values", "values": [1, 1, 1]}
        for field in (
            "beam_translation",
            "beam_rotation",
            "moment_balance",
            "rigid_translation",
            "rigid_rotation",
        ):
            scales.append(
                {"kind": "uniform_components", "field": field, "targets": [], "values": [1, 1, 1]}
            )
        example = json.loads(EXAMPLE_PATH.with_name("case-schema-weld-example.json").read_bytes())
        self.assertEqual(example, {**fragments["Joint.weld"], "first_end": "start"})
        valid = copy.deepcopy(example)
        valid["second"] = {"kind": "beam", "id": "2"}
        valid["second_end"] = "end"
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "weld.json"

            def check(weld, failure=None):
                model["joints"] = [weld]
                data = json_bytes(case)
                path.write_bytes(data)
                output = cli("validate", path)
                self.assertEqual(output.returncode, 0 if failure is None else 2, output.stderr)
                for result in (uvlas.load_case(path), uvlas.case_from_dict(case)):
                    if failure is None:
                        self.assertTrue(result.ok)
                    else:
                        self.assert_failure(result, failure)
                self.assertEqual(path.read_bytes(), data)

            check(fragments["Joint.weld"], uvlas.FailureCode.InvalidInput)
            check(example)
            check(valid)
            retained = uvlas.load_case(path).value
            try:
                original = retained.source_sha256
                for side in ("first", "second"):
                    with self.subTest(side=side):
                        key = side + "_end"
                        missing = copy.deepcopy(valid)
                        del missing[key]
                        check(missing, uvlas.FailureCode.InvalidInput)
                        for target in ("rigid", "shell"):
                            wrong = copy.deepcopy(valid)
                            wrong[side] = {"kind": target, "id": "1"}
                            check(wrong, uvlas.FailureCode.InvalidInput)
                            del wrong[key]
                            check(wrong)
                        check({**valid, key: "Start"}, uvlas.FailureCode.Unsupported)
                        check({**valid, key: 0}, uvlas.FailureCode.InvalidInput)
                        check(
                            {**valid, side: {"kind": "beam", "id": "99"}},
                            uvlas.FailureCode.InvalidInput,
                        )
                        check({**valid, key: "end" if side == "first" else "start"})
                        self.assertNotEqual(uvlas.load_case(path).value.source_sha256, original)
                        self.assertEqual(retained.source_sha256, original)
            finally:
                # The checked file and its root must close before Windows removes them.
                del retained

    def test_reference_digest_precedes_role_validation(self):
        case = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
        reference = copy.deepcopy(EXAMPLES["fragments"]["ComparisonReference.file"])
        reference["source"].update(
            source_id="900", path="sample.csv", sha256=hashlib.sha256(b"abc").hexdigest()
        )
        reference.update(columns=["x", "y", "z"], uncertainty=[0, 0, 0])
        case["observations"][0]["comparison"]["reference"] = reference
        with tempfile.TemporaryDirectory() as workspace:
            path = Path(workspace) / "case.json"
            external = path.with_name("sample.csv")
            path.write_bytes(json_bytes(case))
            external.write_bytes(b"xyz")
            failed_digest = cli("validate", path)
            self.assertEqual(failed_digest.returncode, 2)
            self.assertIn(b"SHA-256 mismatch", failed_digest.stderr)
            self.assert_failure(uvlas.load_case(path), uvlas.FailureCode.InvalidInput)

            external.write_bytes(b"abc")
            self.assertIn(b"dependency validation is unsupported", cli("validate", path).stderr)
            self.assert_failure(uvlas.load_case(path), uvlas.FailureCode.Unsupported)
            self.assert_failure(uvlas.case_from_dict(case), uvlas.FailureCode.InvalidInput)
            self.assert_failure(
                uvlas.case_from_dict(case, reference_root=path.parent),
                uvlas.FailureCode.Unsupported,
            )

    def test_unrecognized_reference_formats_require_matching_digest_first(self):
        # IO4-01/02. Isolate each unsupported role behind valid prerequisites.
        fixture = Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1/gmsh"
        fragments = EXAMPLES["fragments"]
        cases = (
            ("Geometry.gmsh", "/model/geometry/1/reference/file"),
            ("BranchSeed.prepared", "/analysis/branch/seed/history"),
            ("Initial.prepared_history", "/initial/file"),
        )
        for variant, pointer in cases:
            with self.subTest(variant=variant), tempfile.TemporaryDirectory() as workspace:
                root = Path(workspace)
                case = copy.deepcopy(EXAMPLES["schema_examples"]["coupled_transient"])
                row = copy.deepcopy(fragments[variant])
                if variant == "Geometry.gmsh":
                    case["model"]["geometry"].append(row)
                    for key, name in (("mesh", "plate.msh"), ("sidecar", "plate-gmsh.json")):
                        data = (fixture / name).read_bytes()
                        (root / name).write_bytes(data)
                        row[key].update(path=name, sha256=hashlib.sha256(data).hexdigest())
                    reference = row["reference"]["file"]
                elif variant == "BranchSeed.prepared":
                    case["analysis"]["branch"]["seed"] = row
                    reference = row["history"]
                else:
                    case["initial"] = row
                    reference = row["file"]
                reference.update(
                    source_id="44", path="source.dat", sha256=hashlib.sha256(b"abc").hexdigest()
                )
                path = root / "case.json"
                path.write_bytes(json_bytes(case))
                for payload, code, message in (
                    (
                        b"abc",
                        uvlas.FailureCode.Unsupported,
                        "external reference dependency validation is unsupported",
                    ),
                    (b"abd", uvlas.FailureCode.InvalidInput, "reference SHA-256 mismatch"),
                ):
                    with self.subTest(payload=payload):
                        (root / "source.dat").write_bytes(payload)
                        expected = f"{message} at {pointer}"
                        result = cli("validate", path)
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, b"")
                        self.assertEqual(result.stderr.rstrip(), f"validate: {expected}".encode())
                        for reply in (
                            uvlas.load_case(path),
                            uvlas.case_from_dict(case, reference_root=root),
                        ):
                            self.assert_failure(reply, code)
                            self.assertEqual(reply.diagnostic, expected)

    def test_gmsh_sidecar_geometry_must_match_its_declaring_case(self):
        # IO4-04. Vary only the sidecar ID and its authenticated hash. Omit
        # observation files, which would bind a different comparison condition.
        fixture = Path(__file__).resolve().parents[1] / "io/fixtures/r05-dead-traction-v1/gmsh"
        case = json.loads((fixture / "case.json").read_bytes())
        for observation in case["observations"]:
            observation["comparison"]["reference"] = {"kind": "none"}
        geometry = case["model"]["geometry"][1]
        self.assertEqual(geometry["id"], "2")
        self.assertEqual(case["model"]["geometry"][0]["id"], "1")
        sidecar = (fixture / "plate-gmsh.json").read_bytes()
        changed = sidecar.replace(b'"geometry": "2"', b'"geometry": "1"', 1)
        self.assertNotEqual(sidecar, changed)
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            mesh = (fixture / "plate.msh").read_bytes()
            (root / "plate.msh").write_bytes(mesh)
            path = root / "case.json"
            for data, valid in ((sidecar, True), (changed, False), (sidecar, True)):
                with self.subTest(geometry=json.loads(data)["geometry"]):
                    (root / "plate-gmsh.json").write_bytes(data)
                    geometry["sidecar"]["sha256"] = hashlib.sha256(data).hexdigest()
                    path.write_bytes(json_bytes(case))
                    result = cli("validate", path)
                    expected = "Gmsh sidecar format at /model/geometry/1/sidecar"
                    if valid:
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertEqual(result.stdout.strip(), b"Case validation succeeded.")
                        self.assertEqual(result.stderr, b"")
                    else:
                        self.assertEqual(result.returncode, 2)
                        self.assertEqual(result.stdout, b"")
                        self.assertEqual(result.stderr.rstrip(), f"validate: {expected}".encode())
                    for reply in (
                        uvlas.load_case(path),
                        uvlas.case_from_dict(case, reference_root=root),
                    ):
                        if valid:
                            self.assertTrue(reply.ok, reply.diagnostic)
                        else:
                            self.assert_failure(reply, uvlas.FailureCode.InvalidInput)
                            self.assertEqual(reply.diagnostic, expected)
                        del reply
                    self.assertEqual((root / "plate.msh").read_bytes(), mesh)
                    self.assertEqual((root / "plate-gmsh.json").read_bytes(), data)
                    self.assertEqual(path.read_bytes(), json_bytes(case))

    def test_sidecar_roles_are_read_at_the_shared_case_entry(self):
        case = copy.deepcopy(EXAMPLES["schema_examples"]["coupled_transient"])
        geometry = copy.deepcopy(EXAMPLES["fragments"]["Geometry.nastran"])
        deck = b"BEGIN BULK\nGRID,1,,3.0,4.0,5.0\nENDDATA\n"
        geometry["deck"].update(
            source_id="300", path="skin.bdf", sha256=hashlib.sha256(deck).hexdigest()
        )
        geometry["sidecar"].update(source_id="301", path="skin.json")
        case["model"]["geometry"].append(geometry)
        sidecar = {
            "schema": "uvlas.nastran-sidecar/1",
            "geometry": geometry["id"],
            "generator": "MSC Nastran 2022.1",
            "units": {"length": "m", "mass": "kg", "time": "s", "angle": "deg"},
            **{key: [] for key in ("shells", "materials", "beams", "masses", "supports", "joints")},
        }
        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            path = root / "case.json"
            (root / "skin.bdf").write_bytes(deck)
            cases = {
                "matching geometry": json_bytes(sidecar),
                "malformed sidecar": b"{}",
                "different geometry": json_bytes({**sidecar, "geometry": "999"}),
            }
            for scenario, data in cases.items():
                with self.subTest(scenario=scenario):
                    geometry["sidecar"]["sha256"] = hashlib.sha256(data).hexdigest()
                    (root / "skin.json").write_bytes(data)
                    path.write_bytes(json_bytes(case))
                    result = uvlas.load_case(path)
                    other = uvlas.case_from_dict(case, reference_root=root)
                    output = cli("validate", path)
                    try:
                        if scenario == "matching geometry":
                            self.assertTrue(result.ok)
                            self.assertTrue(other.ok)
                            self.assertEqual(output.returncode, 0, output.stderr)
                        else:
                            self.assert_failure(result, uvlas.FailureCode.InvalidInput)
                            self.assert_failure(other, uvlas.FailureCode.InvalidInput)
                            self.assertEqual(output.returncode, 2, output.stderr)
                            self.assertIn(b"Nastran sidecar format", output.stderr)
                    finally:
                        del result, other

    def test_static_observation_references_across_input_routes(self):
        verification = Path(__file__).resolve().parents[2] / "docs/verification/IM-06"
        witness = runpy.run_path(str(verification / "check-static-observation-example.py"))
        read_reference = witness["read_json"]
        condition_digest = witness["condition"]
        fixture = Path(__file__).with_name("fixtures") / "static-observation"
        case_bytes = (verification / "static-observation-case.json").read_bytes()
        reference_bytes = (verification / "parametric-observations.json").read_bytes()
        diagnostics = b"/observations/0/comparison/reference/source"

        with tempfile.TemporaryDirectory() as workspace:
            root = Path(workspace)
            path = root / "case.json"
            reference_path = root / "parametric-observations.json"

            def acquisition(filename, source, role):
                data = (fixture / filename).read_bytes()
                (root / filename).write_bytes(data)
                return {
                    "source_id": source,
                    "path": filename,
                    "sha256": hashlib.sha256(data).hexdigest(),
                    "role": role,
                }

            geometries = {
                "parametric": None,
                "gmsh": {
                    "kind": "gmsh",
                    "id": "1",
                    "mesh": acquisition("plate.msh", "1", "gmsh-msh4.1-ascii"),
                    "sidecar": acquisition("plate-gmsh.json", "2", "gmsh-sidecar"),
                    "reference": {
                        "kind": "fit",
                        "degree": 1,
                        "distance_budget": 1e-12,
                        "normal_budget": 1e-12,
                        "conversion_observations": ["1"],
                    },
                },
                "nastran": {
                    "kind": "nastran",
                    "id": "1",
                    "deck": acquisition("plate.bdf", "1", "nastran-deck"),
                    "sidecar": acquisition("plate-nastran.json", "2", "nastran-sidecar"),
                    "dialect": "msc-2022.1",
                    "mode": "structural-extraction",
                    "excluded_cards": [],
                },
            }

            def publish(case, reference):
                data = expected_dictionary_source(reference).encode("utf-8")
                reference_path.write_bytes(data)
                digest = hashlib.sha256(data).hexdigest()
                for observation in case["observations"]:
                    observation["comparison"]["reference"]["source"]["sha256"] = digest
                path.write_bytes(json_bytes(case))

            for route, external in geometries.items():
                with self.subTest(route=route):
                    case = json.loads(case_bytes)
                    if external is not None:
                        case["model"]["geometry"] = [external]
                        self.check_restart_origin(case, root, external)
                        model = case["model"]
                        shell = model["shells"][0]
                        self.assertEqual(shell["geometry"], external["id"])
                        self.assertEqual(model["supports"][0]["region"]["geometry"], external["id"])
                        self.assertEqual(shell["loads"][0]["region"]["geometry"], external["id"])
                        mapping = json.loads((root / external["sidecar"]["path"]).read_bytes())
                        self.assertEqual(mapping["geometry"], external["id"])
                        self.assertEqual(mapping["shells"][0]["shell"], shell["id"])
                        self.assertTrue(mapping["supports"])
                        self.assertEqual(
                            {support["support"] for support in mapping["supports"]},
                            {model["supports"][0]["id"]},
                        )
                    reference = read_reference(reference_bytes)
                    reference["condition_sha256"] = condition_digest(
                        read_reference(json_bytes(case))
                    )
                    reference["observations"].reverse()
                    for observation in reference["observations"]:
                        observation["components"].reverse()
                    publish(case, reference)
                    output = cli("validate", path)
                    self.assertEqual(output.returncode, 0, output.stderr)
                    self.assertTrue(uvlas.load_case(path).ok)
                    exact = json.loads(path.read_bytes(), parse_float=Decimal)
                    exact_bytes = expected_dictionary_source(exact).encode("utf-8")
                    self.assertEqual(
                        condition_digest(read_reference(exact_bytes)), reference["condition_sha256"]
                    )
                    loaded_exact = uvlas.case_from_dict(exact, reference_root=root)
                    try:
                        self.assertTrue(loaded_exact.ok)
                        self.assertEqual(
                            loaded_exact.value.source_sha256, hashlib.sha256(exact_bytes).digest()
                        )
                        self.assertEqual(loaded_exact.value.source_byte_count, len(exact_bytes))
                        self.assert_failure(
                            uvlas.case_from_dict(exact), uvlas.FailureCode.InvalidInput
                        )

                        dictionary_condition = condition_digest(
                            read_reference(expected_dictionary_source(case))
                        )
                        if dictionary_condition != reference["condition_sha256"]:
                            self.assert_failure(
                                uvlas.case_from_dict(case, reference_root=root),
                                uvlas.FailureCode.InvalidInput,
                            )
                        reference["condition_sha256"] = dictionary_condition
                        publish(case, reference)
                        self.assertTrue(uvlas.case_from_dict(case, reference_root=root).ok)
                        reference_path.write_bytes(reference_path.read_bytes() + b" ")
                        self.assert_failure(
                            uvlas.case_from_dict(exact, reference_root=root),
                            uvlas.FailureCode.InvalidInput,
                        )
                        exact.clear()
                        self.assertEqual(
                            loaded_exact.value.source_sha256, hashlib.sha256(exact_bytes).digest()
                        )
                    finally:
                        # The checked Case holds the reference root open on Windows.
                        del loaded_exact
                    self.assert_failure(
                        uvlas.case_from_dict(case, reference_root=root),
                        uvlas.FailureCode.InvalidInput,
                    )
                    self.assertIn(b"SHA-256 mismatch", cli("validate", path).stderr)

                    reference["condition_sha256"] = condition_digest(
                        read_reference(json_bytes(case))
                    )
                    point = reference["observations"][1]
                    reaction = reference["observations"][0]
                    self.assertEqual(point["id"], "1")
                    self.assertEqual(reaction["id"], "2")
                    controls = [
                        (reference, "condition_sha256", "0" * 64),
                        (point["observation"]["point"], "side", "upper"),
                        (point["observation"], "basis", {"kind": "material"}),
                        (point["comparison"], "time_s", 1),
                        (point["comparison"], "time_side", "left"),
                        (point, "components", point["components"][1:]),
                        (point, "components", [*point["components"], point["components"][0]]),
                        (point["components"][0], "unit", "mm"),
                        (point["components"][0], "uncertainty", 1),
                        (point["components"][0], "uncertainty", -1),
                        (reaction["observation"], "origin_m", [2, 1, 4]),
                        (reaction["observation"], "support", "999"),
                    ]
                    for fields, field, value in controls:
                        with self.subTest(field=field, value=value):
                            original = fields[field]
                            fields[field] = value
                            publish(case, reference)
                            self.assert_failure(
                                uvlas.load_case(path), uvlas.FailureCode.InvalidInput
                            )
                            output = cli("validate", path)
                            self.assertEqual(output.returncode, 2, output.stderr)
                            if fields is reaction["observation"]:
                                self.assertIn(
                                    b"/observations/1/comparison/reference/source", output.stderr
                                )
                                self.assertNotIn(diagnostics, output.stderr)
                                # Root, schema, condition, observations, then the reaction.
                                self.assertRegex(output.stderr, rb"\breference node 4\b")
                            else:
                                self.assertIn(diagnostics, output.stderr)
                            fields[field] = original
                    reference["schema"] = "uvlas.observation-reference/2"
                    publish(case, reference)
                    self.assert_failure(uvlas.load_case(path), uvlas.FailureCode.Unsupported)

            case = json.loads(case_bytes)
            template = read_reference(reference_bytes)
            condition = condition_digest(read_reference(json_bytes(case)))
            for index, (row, record) in enumerate(
                zip(case["observations"], template["observations"], strict=True)
            ):
                source = row["comparison"]["reference"]["source"]
                name = f"reference-{index}.json"
                data = expected_dictionary_source(
                    {
                        "schema": template["schema"],
                        "condition_sha256": condition,
                        "observations": [record],
                    }
                ).encode("utf-8")
                (root / name).write_bytes(data)
                source.update(
                    path=name, source_id=str(11 + index), sha256=hashlib.sha256(data).hexdigest()
                )
            path.write_bytes(json_bytes(case))
            self.assertTrue(uvlas.load_case(path).ok)
            self.assertEqual(cli("validate", path).returncode, 0)
            second = root / "reference-1.json"
            record = read_reference(second.read_bytes())
            record["observations"][0]["observation"]["origin_m"][0] = Decimal(5)
            data = expected_dictionary_source(record).encode("utf-8")
            second.write_bytes(data)
            case["observations"][1]["comparison"]["reference"]["source"]["sha256"] = hashlib.sha256(
                data
            ).hexdigest()
            path.write_bytes(json_bytes(case))
            rejected = cli("validate", path)
            self.assertEqual(rejected.returncode, 2, rejected.stderr)
            self.assertIn(b"/observations/1/comparison/reference/source", rejected.stderr)
            self.assertIn(b"reference node", rejected.stderr)

    def test_decimal_number_category_limits_and_context(self):
        case = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
        case["observations"][0]["comparison"]["window"] = [Decimal("-0"), Decimal("0e-20")]
        expected = expected_dictionary_source(case).encode("utf-8")
        for capitals in (0, 1):
            with localcontext() as context:
                context.capitals = capitals
                context.prec = 1
                result = uvlas.case_from_dict(case)
                self.assertTrue(result.ok)
                self.assertEqual(result.value.source_sha256, hashlib.sha256(expected).digest())

        case["resources"]["threads"] = Decimal(1)
        self.assert_failure(uvlas.case_from_dict(case), uvlas.FailureCode.InvalidInput)

        class UntrustedDecimal(Decimal):
            def __str__(self):
                raise AssertionError("custom conversion must not be called")

        for value in (Decimal("NaN"), Decimal("sNaN"), Decimal("Infinity"), UntrustedDecimal(1)):
            with self.subTest(kind=type(value).__name__):
                self.assert_failure(
                    uvlas.case_from_dict({"x": value}), uvlas.FailureCode.InvalidInput
                )
        for length in (1025, 10_000):
            with self.subTest(digits=length):
                self.assert_failure(
                    uvlas.case_from_dict({"x": Decimal("1" * length)}),
                    uvlas.FailureCode.ResourceExceeded,
                )

    def test_dictionary_checks_schema_and_owns_the_copied_input(self):
        case = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
        result = uvlas.case_from_dict(case)
        self.assertTrue(result.ok)
        checked = result.value
        expected = expected_dictionary_source(case).encode("utf-8")
        with tempfile.TemporaryDirectory() as workspace:
            path = Path(workspace) / "expected.json"
            path.write_bytes(expected)
            file_case = uvlas.load_case(path)
            self.assertTrue(file_case.ok)
            self.assertEqual(checked.source_sha256, file_case.value.source_sha256)
            self.assertEqual(checked.source_byte_count, file_case.value.source_byte_count)
            del file_case
        case["schema"] = "uvlas.invalid/1"
        self.assert_failure(uvlas.case_from_dict(case), uvlas.FailureCode.Unsupported)
        self.assertEqual(checked.source_sha256, hashlib.sha256(expected).digest())
        self.assertEqual(checked.source_byte_count, len(expected))

    def test_dictionary_preserves_binary64_and_ignores_the_python_digit_setting(self):
        integer = 2**63
        case = copy.deepcopy(EXAMPLES["schema_examples"]["structural_static"])
        comparison = case["observations"][0]["comparison"]
        comparison["window"] = [float(integer), integer]
        result = uvlas.case_from_dict(case)
        self.assertTrue(result.ok)
        expected = expected_dictionary_source(case).encode("utf-8")
        self.assertEqual(result.value.source_sha256, hashlib.sha256(expected).digest())

        comparison["window"] = [10**700] * 2
        with tempfile.TemporaryDirectory() as workspace:
            path = Path(workspace) / "large.json"
            path.write_bytes(json_bytes(case))
            self.assert_failure(uvlas.load_case(path), uvlas.FailureCode.Nonfinite)
            limit = sys.get_int_max_str_digits()
            try:
                sys.set_int_max_str_digits(640)
                self.assert_failure(uvlas.case_from_dict(case), uvlas.FailureCode.Nonfinite)
            finally:
                sys.set_int_max_str_digits(limit)

    def test_dictionary_rejects_non_json_values_and_over_budget_input(self):
        cycle = []
        cycle.append(cycle)

        class CustomDictionary(dict):
            pass

        for value in (
            None,
            CustomDictionary(),
            {1: True},
            {"x": cycle},
            {"x": (1,)},
            {"x": "\ud800"},
            {"x": float("nan")},
            {"x": float("inf")},
        ):
            with self.subTest(value=repr(value)):
                self.assert_failure(uvlas.case_from_dict(value), uvlas.FailureCode.InvalidInput)

        nested = []
        for _ in range(128):
            nested = [nested]
        for value in (nested, "あ" * 22_000, 1 << 4_097, [None] * 262_144, ["x" * 65_536] * 128):
            with self.subTest(kind=type(value).__name__):
                self.assert_failure(
                    uvlas.case_from_dict({"x": value}), uvlas.FailureCode.ResourceExceeded
                )

    def test_inspection_returns_owned_original_bytes_and_rejects_disagreement(self):
        with tempfile.TemporaryDirectory() as workspace:
            directory = Path(workspace) / "結果 case"
            directory.mkdir()
            resolved = directory / "resolved-case.json"
            case_bytes = '{"sample":"変換済み","n":"18446744073709551615"} \r\n'.encode()
            resolved.write_bytes(case_bytes)
            build = json.loads(cli("--build-info").stdout)
            build["commit"] = "b" * 40
            provenance = json_bytes(
                {
                    "build": build,
                    "original_case": {
                        "source_id": "0",
                        "byte_count": "6",
                        "sha256": hashlib.sha256(b"source").hexdigest(),
                    },
                    "resolved_case_sha256": hashlib.sha256(resolved.read_bytes()).hexdigest(),
                }
            )
            provenance += b" \r\n"
            (directory / "provenance.json").write_bytes(provenance)
            raw = (
                json_bytes(
                    {
                        "completed": True,
                        "exit_code": 0,
                        "failure": None,
                        "last_accepted": None,
                        "provenance_sha256": hashlib.sha256(provenance).hexdigest(),
                    }
                )
                + b"\r\n"
            )
            (directory / "status.json").write_bytes(raw)
            output = cli("inspect", directory)
            self.assertEqual(output.returncode, 0, output.stderr)
            inspected = uvlas.inspect_result(directory)
            self.assertTrue(inspected.ok)
            verified = inspected.value
            self.assertEqual(verified, raw)
            self.assertEqual(output.stdout, raw)

            selected = uvlas.inspect_result(directory, provenance=True)
            self.assertTrue(selected.ok)
            owned = selected.value
            del selected
            self.assertEqual(owned, provenance)
            self.assertEqual(uvlas.inspect_result(directory, provenance=False).value, raw)
            self.assertEqual(
                hashlib.sha256(owned).hexdigest(), json.loads(raw)["provenance_sha256"]
            )
            self.assertEqual(json.loads(owned)["build"]["commit"], "b" * 40)
            output = cli("inspect", directory, "--provenance")
            self.assertEqual(output.returncode, 0, output.stderr)
            self.assertEqual(output.stdout, owned)
            result = uvlas.inspect_result(directory, resolved_case=True)
            self.assertTrue(result.ok)
            saved = result.value
            del result
            self.assertIsInstance(saved, bytes)
            self.assertEqual(saved, case_bytes)
            self.assertEqual(
                hashlib.sha256(saved).hexdigest(), json.loads(owned)["resolved_case_sha256"]
            )
            selected_case = cli("inspect", directory, "--resolved-case")
            self.assertEqual(selected_case.returncode, 0, selected_case.stderr)
            self.assertEqual(selected_case.stdout, saved)
            self.assertEqual(uvlas.inspect_result(directory, resolved_case=False).value, raw)
            self.assert_failure(
                uvlas.inspect_result(directory, resolved_case=True, provenance=True),
                uvlas.FailureCode.InvalidInput,
            )
            with self.assertRaises(TypeError):
                uvlas.inspect_result(directory, resolved_case="false")
            with self.assertRaises(TypeError):
                uvlas.inspect_result(directory, True)
            with self.assertRaises(TypeError):
                uvlas.inspect_result(directory, provenance="false")

            for name in ("status.json", "provenance.json", "resolved-case.json"):
                with self.subTest(file=name):
                    path = directory / name
                    original = path.read_bytes()
                    path.write_bytes(b"{}")
                    rejected = cli("inspect", directory, "--provenance")
                    self.assertEqual(rejected.returncode, 6)
                    self.assertEqual(rejected.stdout, b"")
                    self.assert_failure(
                        uvlas.inspect_result(directory, provenance=True),
                        uvlas.FailureCode.InvalidInput,
                    )
                    rejected = cli("inspect", directory, "--resolved-case")
                    self.assertEqual(rejected.returncode, 6)
                    self.assertEqual(rejected.stdout, b"")
                    self.assert_failure(
                        uvlas.inspect_result(directory, resolved_case=True),
                        uvlas.FailureCode.InvalidInput,
                    )
                    self.assertEqual(owned, provenance)
                    self.assertEqual(saved, case_bytes)
                    path.write_bytes(original)
            resolved.write_bytes(b"{}")
            self.assertEqual(cli("inspect", directory).returncode, 6)
            self.assert_failure(uvlas.inspect_result(directory), uvlas.FailureCode.InvalidInput)
            self.assertEqual(verified, raw)

            # A leftover file is not part of a run without a declared digest.
            metadata = json.loads(provenance)
            metadata["resolved_case_sha256"] = None
            detached = json_bytes(metadata)
            (directory / "provenance.json").write_bytes(detached)
            status = json.loads(raw)
            status["provenance_sha256"] = hashlib.sha256(detached).hexdigest()
            (directory / "status.json").write_bytes(json_bytes(status))
            self.assertTrue(uvlas.inspect_result(directory).ok)
            self.assert_failure(
                uvlas.inspect_result(directory, resolved_case=True),
                uvlas.FailureCode.InvalidInput,
            )
            self.assertEqual(saved, case_bytes)


if __name__ == "__main__":
    unittest.main()
