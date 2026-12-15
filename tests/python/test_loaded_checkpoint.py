"""IO4-06, V-STATE: challenge an in-flight loaded checkpoint through both entries."""

import hashlib
import json
import runpy
import struct
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

# Use the same CLI and Python extension that wrote the checkpoint.
SCRIPT = Path(__file__).resolve()
FIXTURE = runpy.run_path(str(SCRIPT.with_name("test_static_run.py")))
CLI = FIXTURE["CLI"]
uvlas = FIXTURE["uvlas"]
encode = FIXTURE["encode"]
BUDGET = "chunk-resume-budget-v1.bin"
LOW = "chunk-flat-rhs-lo-v2.bin"
ROLES = ("cli", "python")


def read_files(folder):
    return {p.name: p.read_bytes() for p in folder.iterdir()}


def failure_worker():
    reply = uvlas.resume("checkpoint-7", case="input/case.json", si_requirements="requests.json")
    if reply.ok:
        raise RuntimeError("Unexpectedly resumed a rejected checkpoint")
    failure = reply.failure
    counts = failure.details["resources"]
    if counts is not None:
        counts["kind"] = counts["kind"].name
    print(json.dumps([reply.diagnostic, failure.code.name, failure.operation.name, counts]))


def inputs(folder, *, young=200, iterations=4):
    folder.mkdir()
    root = folder / "input"
    root.mkdir()
    source, pressure, reference = FIXTURE["uniaxial_plate"](young=young)
    if iterations != 4:
        source = source.replace(
            b'"maximum_total_iterations":4', f'"maximum_total_iterations":{iterations}'.encode()
        )
    case = root / "case.json"
    case.write_bytes(source)
    (root / "observations.json").write_bytes(reference)
    requests = FIXTURE["requests"](case)
    FIXTURE["StaticRun"]().check_loaded_reference(source, pressure, reference, requests)
    requests["quantities"].reverse()
    (folder / "requests.json").write_bytes(encode(requests))
    (folder / "checkpoint-7").mkdir()
    # The file beside the relocated Case is authoritative.
    (folder / "observations.json").write_bytes(b"{}")


def with_budget(saved, record):
    # Update the digest as well so that malformed records reach the budget decoder.
    payload = struct.pack("<4Q", *record)
    manifest = json.loads(saved["manifest.json"])
    entry = next(chunk for chunk in manifest["chunks"] if chunk["name"] == "resume-budget-v1")
    entry["sha256"] = hashlib.sha256(payload).hexdigest()
    return saved | {BUDGET: payload, "manifest.json": encode(manifest)}


class LoadedCheckpoint(unittest.TestCase):
    def reject(self, role, folder, saved, code, stage="checkpoint admission"):
        checkpoint = folder / "checkpoint-7"
        for name, data in saved.items():
            (checkpoint / name).write_bytes(data)
        before = read_files(folder / "input")
        request = (folder / "requests.json").read_bytes()
        if role == "cli":
            command = [
                CLI,
                "resume",
                "checkpoint-7",
                "--case",
                "input/case.json",
                "--si-requirements",
                "requests.json",
            ]
        else:
            command = [sys.executable, "-I", SCRIPT, Path(uvlas.__file__).parent, CLI, "--failure"]
        result = subprocess.run(
            command,
            cwd=folder,
            capture_output=True,
            check=False,
            timeout=60 if stage == "checkpoint admission" else 7300,
        )
        counts = None
        if role == "cli":
            self.assertEqual(
                result.returncode, 5 if code == "ResourceExceeded" else 6, result.stderr
            )
            self.assertEqual(result.stderr.rstrip(), f"resume: {stage}".encode())
            self.assertEqual(result.stdout, b"")
        else:
            self.assertEqual(result.returncode, 0, result.stderr)
            diagnostic, reason, operation, counts = json.loads(result.stdout)
            self.assertEqual((diagnostic, reason), (stage, code))
            self.assertEqual(operation, "Recover")
            self.assertEqual(counts is not None, code == "ResourceExceeded")
        self.assertEqual(saved, read_files(checkpoint))
        self.assertEqual(request, (folder / "requests.json").read_bytes())
        self.assertEqual(
            {p.name for p in folder.iterdir()},
            {"checkpoint-7", "input", "requests.json", "observations.json"},
        )
        self.assertEqual((folder / "observations.json").read_bytes(), b"{}")
        output = folder / "input/results"
        if stage == "flat equilibrium":
            self.assertEqual(
                set(output.iterdir()),
                {output / f for f in ("status.json", "resolved-case.json", "provenance.json")},
            )
            status = json.loads((output / "status.json").read_bytes())
            self.assertFalse(status["completed"])
            self.assertEqual(status["exit_code"], 5)
            self.assertEqual(status["failure"]["code"], code)
            self.assertEqual(status["failure"]["operation"], "Recover")
            self.assertEqual(
                status["failure"]["details"]["resources"],
                {"kind": "Iterations", "required": "1", "observed": "1"},
            )
            self.assertIsNone(status["last_accepted"])
        else:
            self.assertFalse(output.exists())
        self.assertEqual(
            {p.name for p in (folder / "input").iterdir()},
            set(before) | ({"results"} if stage == "flat equilibrium" else set()),
        )
        for name, data in before.items():
            self.assertEqual((folder / "input" / name).read_bytes(), data)
        return counts

    def admission(self, role, folder, saved):
        inputs(folder)
        wall, elapsed, steps, used = struct.unpack("<4Q", saved[BUDGET])
        self.assertEqual((wall, steps, used), (7_200_000_000_000, 4, 1))
        # A matching version still requires a budget. Remove it from both
        # the directory and the manifest so the file list remains consistent.
        manifest = json.loads(saved["manifest.json"])
        manifest["chunks"] = [
            chunk for chunk in manifest["chunks"] if chunk["name"] != "resume-budget-v1"
        ]
        missing = {name: data for name, data in saved.items() if name != BUDGET}
        missing["manifest.json"] = encode(manifest)
        self.reject(role, folder, missing, "CheckpointCorrupt")
        manifest = json.loads(saved["manifest.json"])
        entry = next(chunk for chunk in manifest["chunks"] if chunk["name"] == "resume-budget-v1")
        entry["shape"] = [2, 2]
        self.reject(role, folder, saved | {"manifest.json": encode(manifest)}, "CheckpointCorrupt")
        low = saved[LOW]
        flipped = bytes([low[0] ^ 1]) + low[1:]
        self.reject(role, folder, saved | {LOW: flipped}, "CheckpointCorrupt")
        manifest = json.loads(saved["manifest.json"])
        manifest["fingerprints"]["version"] = "0" * 64
        self.reject(
            role, folder, saved | {"manifest.json": encode(manifest)}, "CheckpointIncompatible"
        )
        for record in (
            (0, 0, steps, used),
            (wall, wall + 1, steps, used),
            (wall, elapsed, steps, 0),
            (wall, elapsed, steps, 2),
            (wall, elapsed, 0, used),
        ):
            self.reject(role, folder, with_budget(saved, record), "CheckpointCorrupt")
        # The smaller of the original and current limit governs admission.
        for cap in (wall // 2, wall, wall * 2):
            effective = min(wall, cap)
            record = (cap, effective, steps, used)
            counts = self.reject(role, folder, with_budget(saved, record), "ResourceExceeded")
            if role == "python":
                self.assertEqual(
                    counts, {"kind": "Nanoseconds", "required": effective, "observed": effective}
                )
        # The checkpoint itself has one nanosecond left. Reading the Case,
        # requirements and checkpoint has already consumed that allowance.
        record = (wall, wall - 1, steps, used)
        counts = self.reject(role, folder, with_budget(saved, record), "ResourceExceeded")
        if role == "python":
            self.assertEqual(counts["kind"], "Nanoseconds")
            self.assertEqual(counts["observed"], 1)
            self.assertGreaterEqual(counts["required"], 1)

        # The saved counter is valid. Only the receiving Case lowers its limit.
        denied = folder.with_name(folder.name + "-zero")
        inputs(denied, iterations=0)
        counts = self.reject(role, denied, saved, "ResourceExceeded")
        if role == "python":
            self.assertEqual(counts, {"kind": "Iterations", "required": 1, "observed": 0})

    def save(self, role, folder):
        folder.mkdir()
        source, _, reference = FIXTURE["uniaxial_plate"]()
        case = folder / "case.json"
        case.write_bytes(source)
        (folder / "observations.json").write_bytes(reference)
        (folder / "requests.json").write_bytes(encode(FIXTURE["requests"](case)))
        fixture = FIXTURE["StaticRun"]()
        fixture.invoke_recovery(role, "save", folder, timeout=7300)
        saved = read_files(folder / "checkpoint-7")
        fixture.check_loaded_rhs(saved)
        return saved

    def changed(self, role, folder, saved):
        # Double the stiffness and applied traction. Displacements are
        # unchanged, but the two solutions have different reactions.
        inputs(folder, young=400)
        self.reject(role, folder, saved, "CheckpointIncompatible", "checkpoint recovery")

    def last(self, role, folder, saved):
        inputs(folder, iterations=1)
        counts = self.reject(role, folder, saved, "ResourceExceeded", "flat equilibrium")
        if role == "python":
            self.assertEqual(counts, {"kind": "Iterations", "required": 1, "observed": 1})

    def test_state_layout(self):
        # Only the version and the manifest layout are used at this stage.
        # Derive the version independently from the three framed records.
        def frame(data):
            return struct.pack("<Q", len(data)) + data

        codec = b"pg-flat-rhs-v2"
        planes = (b"flat-rhs-hi-v2", b"flat-rhs-lo-v2")
        digest = hashlib.sha256(codec + b"".join(map(frame, planes))).digest()
        version = hashlib.sha256(
            frame(b"uvlas.checkpoint.fingerprint")
            + frame(b"version")
            + struct.pack("<QQ", 2, 3)
            + frame(b"container.schema")
            + frame(b"uvlas.checkpoint/1")
            + frame(codec)
            + frame(digest)
            + frame(b"resume.budget")
            + frame(b"resume-budget-v1")
        ).hexdigest()

        def fixture(rows, extra=False):
            chunks = []
            files = {}

            def put(name, dtype, data):
                chunks.append(
                    {
                        "name": name,
                        "dtype": dtype,
                        "shape": [len(data) // 8],
                        "bytes": len(data),
                        "sha256": hashlib.sha256(data).hexdigest(),
                    }
                )
                files[f"chunk-{name}.bin"] = data

            for name, count in (
                ("build", 72),
                ("pg-gram", 31),
                ("runtime-images", 26),
                ("thread-fp", 5),
            ):
                put(f"environment-{name}", "u64", bytes(8 * count))
            for plane in planes:
                put(plane.decode(), "f64", bytes(8 * rows))
            put("resume-budget-v1", "u64", struct.pack("<4Q", 7_200_000_000_000, 1, 4, 1))
            if extra:
                put("flat-rhs-lo-v1", "f64", bytes(8 * rows))
            keys = ("model", "basis", "material", "constraint", "algorithm", "precision")
            files["manifest.json"] = encode(
                {
                    "schema": "uvlas.checkpoint/1",
                    "byte_order": "little",
                    "fingerprints": dict.fromkeys(keys, "0" * 64) | {"version": version},
                    "chunks": chunks,
                }
            )
            return files

        # A zero receiving budget prevents any tangent assembly. The valid XYZ
        # shape must reach that check. Malformed shapes fail before it, even
        # when shape, payload size and SHA-256 agree in the generic container.
        with tempfile.TemporaryDirectory() as directory:
            for role in ROLES:
                for rows, extra in ((216, False), (215, False), (217, False), (216, True)):
                    with self.subTest(role=role, rows=rows, extra=extra):
                        folder = Path(directory) / f"{role}-{rows}-{extra}"
                        inputs(folder, iterations=0)
                        valid = rows == 216 and not extra
                        code = "ResourceExceeded" if valid else "CheckpointCorrupt"
                        counts = self.reject(role, folder, fixture(rows, extra), code)
                        if valid and role == "python":
                            self.assertEqual(
                                counts, {"kind": "Iterations", "required": 1, "observed": 0}
                            )

    def test_loaded_boundaries(self):
        with tempfile.TemporaryDirectory() as temporary, ThreadPoolExecutor(max_workers=4) as pool:
            root = Path(temporary)
            jobs = {role: pool.submit(self.save, role, root / role) for role in ROLES}
            trials = []
            for role, job in jobs.items():
                saved = job.result()
                for check in (self.admission, self.changed, self.last):
                    trials.append(
                        pool.submit(check, role, root / f"{role}-{check.__name__}", saved)
                    )
            for task in trials:
                task.result()

    def split_inputs(self, folder, *, saving):
        source, pressure, refs = FIXTURE["uniaxial_plate"](separate=True)
        if saving:
            earlier = source.replace(b'"observations":["2","1"]', b'"observations":["1","2"]')
            self.assertNotEqual(earlier, source)
            for name in refs:
                earlier = earlier.replace(name.encode(), f"old-{name}".encode())
            source = earlier
            refs = {f"old-{name}": data for name, data in refs.items()}
        folder.mkdir()
        for name, data in refs.items():
            (folder / name).write_bytes(data)
        case = folder / "case.json"
        case.write_bytes(source)
        request = FIXTURE["requests"](case)
        self.assertEqual(len(request["quantities"]), 273)
        (folder / "requests.json").write_bytes(encode(request))
        return source, pressure, refs

    def split_receiver(self, role, folder, saved, *, change):
        fixture = FIXTURE["StaticRun"]()
        folder.mkdir()
        source, _, references = self.split_inputs(folder / "input", saving=False)
        case = folder / "input/case.json"
        requirements = (folder / "input/requests.json").rename(folder / "requests.json")
        checkpoint = folder / "checkpoint-7"
        checkpoint.mkdir()
        for name, data in saved.items():
            (checkpoint / name).write_bytes(data)
        request = json.loads(requirements.read_bytes())
        request["quantities"].reverse()
        if change:
            # Same physical model, solved vector and SI requirements. Only
            # one scale or two identically dimensioned comparison axes differ.
            old, new = change
            modified = source.replace(old, new, 1)
            self.assertNotEqual(modified, source)
            case.write_bytes(modified)
            updated = FIXTURE["requests"](case)
            self.assertEqual(updated["quantities"], list(reversed(request["quantities"])))
            request.update(
                source_sha256=updated["source_sha256"],
                source_byte_count=updated["source_byte_count"],
            )
            requirements.write_bytes(encode(request))
            (folder / "observations.json").write_bytes(b"{}")
            self.reject(role, folder, saved, "CheckpointIncompatible", "checkpoint recovery")
            return

        requirements.write_bytes(encode(request))
        for index, (name, data) in enumerate(references.items()):
            # The working directory may hold a valid file of either name.
            path = folder / "input" / name
            (folder / name).write_bytes(data)
            path.write_bytes(data + b" ")
            fixture.invoke_recovery(
                role, "resume", folder, invalid=b"reference SHA-256 mismatch", observation=index
            )
            self.assertEqual(path.read_bytes(), data + b" ")
            self.assertEqual(read_files(checkpoint), saved)
            path.write_bytes(data)
            (folder / name).write_bytes(b"{}")
        fixture.invoke_recovery(role, "resume", folder, timeout=7300)
        self.assertEqual(saved, read_files(checkpoint))
        self.assertEqual(requirements.read_bytes(), encode(request))
        self.assertEqual(case.read_bytes(), source)
        for name, data in references.items():
            self.assertEqual((folder / "input" / name).read_bytes(), data)
            self.assertEqual((folder / name).read_bytes(), b"{}")
        return read_files(folder / "input/results")

    def test_split_recovery(self):
        fixture = FIXTURE["StaticRun"]()

        def trial(role, action):
            folder = root / f"{role}-{action}"
            saving = action == "save"
            self.split_inputs(folder, saving=saving)
            before = read_files(folder)
            fixture.invoke_recovery(role, action, folder, timeout=7300)
            for name, data in before.items():
                self.assertEqual((folder / name).read_bytes(), data)
            if not saving:
                return read_files(folder / "results"), None
            saved = read_files(folder / "checkpoint-7")
            rhs = fixture.check_loaded_rhs(saved)
            if role == "cli":
                change = (b'"scale":[1,1,1]', b'"scale":[2,1,1]')
            else:
                change = (b'"columns":["Mz","My"', b'"columns":["My","Mz"')
            self.split_receiver(role, root / f"changed-{role}", saved, change=change)
            files = self.split_receiver(role, root / f"receiver-{role}", saved, change=None)
            return files, rhs

        with tempfile.TemporaryDirectory() as directory, ThreadPoolExecutor(max_workers=4) as pool:
            root = Path(directory)
            jobs = {(r, a): pool.submit(trial, r, a) for r in ROLES for a in ("save", "run")}
            results = {key: job.result() for key, job in jobs.items()}
        self.assertEqual(results["cli", "save"][1], results["python", "save"][1])
        source, pressure, _ = FIXTURE["uniaxial_plate"](separate=True)
        force = pressure / 50
        values = [Fraction(3, 4 * 2**28), 0, 0, -force, 0, 0, 0, 3 * force, -force / 2]
        fixture.check_loaded_plate(
            {key: value[0] for key, value in results.items()}, values, source
        )


if __name__ == "__main__":
    if sys.argv[1:] == ["--failure"]:
        failure_worker()
    else:
        unittest.main()
