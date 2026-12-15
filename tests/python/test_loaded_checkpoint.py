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
                {"kind": "Iterations", "required": "2", "observed": "1"},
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
            self.assertEqual(counts, {"kind": "Iterations", "required": 2, "observed": 1})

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


if __name__ == "__main__":
    if sys.argv[1:] == ["--failure"]:
        failure_worker()
    else:
        unittest.main()
