"""IO4-06 / V-STATE: check a retained flat right-hand side across process exit."""

from __future__ import annotations

import hashlib
import importlib
import json
import struct
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

PROBE = Path(sys.argv.pop(1)).resolve()
CLI = Path(sys.argv.pop(1)).resolve()
PHYSICAL = "--physical" in sys.argv
if PHYSICAL:
    sys.argv.remove("--physical")
MODE = "physical" if PHYSICAL else "recovery"
if len(sys.argv) > 1:
    sys.path.insert(0, str(Path(sys.argv.pop(1)).resolve()))
    binding = importlib.import_module("_uvlas")
else:
    binding = None


def digest(data):
    return hashlib.sha256(data).hexdigest()


class FlatRecovery(unittest.TestCase):
    def cli(self, *args):
        result = subprocess.run([CLI, *args], capture_output=True, check=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def check_archive(self, folder, original):
        outputs = {}
        for name, args in (
            ("status", []),
            ("provenance", ["--provenance"]),
            ("resolved-case", ["--resolved-case"]),
        ):
            data = (folder / f"{name}.json").read_bytes()
            self.assertEqual(self.cli("inspect", folder, *args), data)
            if binding:
                result = binding.inspect_result(
                    folder, provenance=name == "provenance", resolved_case=name == "resolved-case"
                )
                self.assertTrue(result.ok)
                self.assertEqual(result.value, data)
            outputs[name] = data
        self.assertEqual(
            json.loads(outputs["status"])["provenance_sha256"], digest(outputs["provenance"])
        )
        metadata = json.loads(outputs["provenance"])
        self.assertEqual(metadata["original_case"]["sha256"], digest(original))
        self.assertEqual(metadata["resolved_case_sha256"], digest(outputs["resolved-case"]))
        self.assertEqual(
            json.loads(outputs["resolved-case"])["original_case_utf8"].encode(), original
        )

    def check_checkpoint(self, folder, rows=216):
        manifest = (folder / "manifest.json").read_bytes()
        chunks = json.loads(manifest)["chunks"]
        self.assertEqual(len(chunks), 7 if PHYSICAL else 6)
        for chunk in chunks:
            payload = (folder / f"chunk-{chunk['name']}.bin").read_bytes()
            self.assertEqual(len(payload), chunk["bytes"])
            self.assertEqual(digest(payload), chunk["sha256"])
        if PHYSICAL:
            budget = (folder / "chunk-resume-budget-v1.bin").read_bytes()
            limit, elapsed, iterations, consumed = struct.unpack("<4Q", budget)
            self.assertEqual((limit, iterations, consumed), (7_200_000_000_000, 1000, 1))
            self.assertTrue(0 < elapsed < limit)
            return digest(manifest)
        exact = Fraction(1, 3)
        high = float(exact)
        low = float(exact - Fraction(high))
        for plane, word in (("hi", high), ("lo", low)):
            payload = (folder / f"chunk-flat-rhs-{plane}-v2.bin").read_bytes()
            self.assertEqual(payload, struct.pack(f"<{rows}d", 0, word, *([0] * (rows - 2))))
        return digest(manifest)

    def check_accepted(self, source):
        path = source / "continuous-accepted.txt"
        data = path.read_bytes()
        path.unlink()
        values = [Fraction(x) for x in data.decode("ascii").splitlines()]
        self.assertEqual(len(values), 1 + 327 + 2 + 6)
        self.assertEqual(values[0], 1)
        lower, upper = values[-8:-6]
        self.assertLessEqual(lower, upper)
        # Dead traction times lateral area and reference length is 2 * .02 * 1.
        self.assertLess(upper, Fraction(-1, 25))
        # The first linearization is uniform extension for zero Poisson ratio.
        # Compare against the Case's algebra allocation, not the total budget.
        case = json.loads((source / "original.json").read_bytes(), parse_float=Decimal)
        point = case["observations"][0]
        algebra = next(g for g in point["budget"]["groups"] if g["kind"] == "algebra")
        extension = Fraction(2, 200)
        expected = (Fraction(3, 4) * extension, Fraction(0), Fraction(0))
        for axis, target in enumerate(expected):
            index = -6 + 2 * axis
            self.assertEqual(values[index], values[index + 1])
            self.assertLessEqual(abs(values[index] - target), Fraction(algebra["absolute"][axis]))
        intervals = source / "continuous-following.txt"
        raw = intervals.read_bytes()
        intervals.unlink()
        entries = [Fraction(line) for line in raw.decode("ascii").splitlines()]
        self.assertEqual(len(entries), 2 * (327 + 327 + 216) + 2)
        for lo, hi in zip(entries[:-2:2], entries[1:-2:2], strict=True):
            self.assertLessEqual(lo, hi)
        self.assertGreater(entries[-2], 0)
        self.assertGreater(entries[-1], 0)
        rhs = entries[4 * 327 : -2]
        midpoints = [(lo + hi) / 2 for lo, hi in zip(rhs[::2], rhs[1::2], strict=True)]
        high = list(map(float, midpoints))
        low = [float(x - Fraction(h)) for x, h in zip(midpoints, high, strict=True)]
        binary = source / "continuous-following.bin"
        words = binary.read_bytes()
        binary.unlink()
        self.assertEqual(len(words), 4 * 216 * 8)
        self.assertEqual(words[: 2 * 216 * 8], struct.pack("<432d", *high, *low))
        second = source / "continuous-second.txt"
        advanced = second.read_bytes()
        second.unlink()
        candidate = [Fraction(line) for line in advanced.decode("ascii").splitlines()]
        self.assertEqual(len(candidate), len(values))
        self.assertEqual(candidate[0], 1)
        self.assertLessEqual(candidate[-8], candidate[-7])
        self.assertLess(candidate[-7], lower)
        # Uniform uniaxial StVK with zero Poisson ratio. Differentiate the
        # nominal stress directly, independently of the reduced tangent.
        stretch = 1 + extension
        residual = 100 * stretch * (stretch**2 - 1) - 2
        derivative = 100 * (3 * stretch**2 - 1)
        next_extension = extension - residual / derivative
        self.assertLess(next_extension, extension)
        expected = (Fraction(3, 4) * next_extension, Fraction(0), Fraction(0))
        for axis, target in enumerate(expected):
            index = -6 + 2 * axis
            self.assertEqual(candidate[index], candidate[index + 1])
            self.assertLessEqual(
                abs(candidate[index] - target), Fraction(algebra["absolute"][axis])
            )
        return {
            "accepted.txt": data,
            "following.txt": raw,
            "following.bin": words,
            "second.txt": advanced,
        }

    def check_candidate(self, source):
        baseline = {}
        for plane in ("hi", "lo"):
            path = source / f"continuous-{plane}.bin"
            baseline[f"{plane}.bin"] = path.read_bytes()
            self.assertEqual(len(baseline[f"{plane}.bin"]), 216 * 8)
            path.unlink()
        for name, count in (("candidate.txt", 327), ("displacement.txt", 3)):
            path = source / f"continuous-{name}"
            baseline[name] = path.read_bytes()
            values = [Fraction(x) for x in baseline[name].decode("ascii").splitlines()]
            self.assertEqual(len(values), count)
            if name == "displacement.txt":
                self.assertEqual([bool(x) for x in values], [True, True, False])
            path.unlink()
        return baseline

    def test_replay(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            subprocess.run([PROBE, f"[.flat-{MODE}-save]"], cwd=root, check=True)
            # Keep the uninterrupted result out of the receiving process's input.
            source = root / "flat-replay"
            baseline = self.check_accepted(source) if PHYSICAL else self.check_candidate(source)
            if PHYSICAL:
                remaining = source / "continuous-remaining.txt"
                self.assertEqual(remaining.read_bytes(), b"998")
                baseline["remaining.txt"] = remaining.read_bytes()
                remaining.unlink()
            target = root / "relocated"
            target.mkdir()
            base = source.rename(target / "flat-replay")
            original = (base / "original.json").read_bytes()
            self.cli("validate", base / "original.json")
            self.check_archive(base / "results", original)
            manifest_sha = self.check_checkpoint(base / "checkpoint-1")
            if not PHYSICAL:
                # Both planes lose or gain one complete zero XYZ triple.
                for rows in (213, 219):
                    self.check_checkpoint(base / f"checkpoint-{rows}", rows)
            if PHYSICAL:
                requirements = json.loads(self.cli("si-catalog", base / "original.json"))
                requirements["schema"] = "uvlas.si-requirements/1"
                requirements["quantities"].reverse()
                for row in requirements["quantities"]:
                    row.update(
                        si_scale={"numerator": "3", "denominator": "3"},
                        absolute="1e-25",
                        relative="0.10e-24",
                    )
                (base / "requirements.json").write_text(json.dumps(requirements), encoding="utf-8")
            restart = {
                "directory": "checkpoint-1",
                "manifest_sha256": manifest_sha,
                "compatibility": "same_environment_bitwise",
                "budget": [],
            }
            self.assertTrue(original.endswith(b"}"))
            receiving = original[:-1] + b',"restart":' + json.dumps(restart).encode() + b"}"
            path = base / "receiving.json"
            path.write_bytes(receiving)
            self.cli("validate", path)
            if binding:
                by_file = binding.load_case(path)
                self.assertTrue(by_file.ok)
                self.assertEqual(by_file.value.source_sha256, hashlib.sha256(receiving).digest())
                # Preserve the declared decimal quantities through the dictionary frontend.
                case = json.loads(receiving, parse_float=Decimal)
                self.assertTrue(binding.case_from_dict(case, base).ok)
                self.assertFalse(binding.case_from_dict(case).ok)
            saved = {p: p.read_bytes() for p in base.rglob("*") if p.is_file()}
            subprocess.run([PROBE, f"[.flat-{MODE}-read]"], cwd=target, check=True)
            for p, data in saved.items():
                self.assertEqual(p.read_bytes(), data, p)
            build = json.loads(self.cli("--build-info"))
            for route in ("file",) if PHYSICAL else ("file", "memory"):
                for name, data in baseline.items():
                    result = base / "received" / f"{route}-{name}"
                    if build["uncommitted_changes"] or build["commit"] == "unknown":
                        self.assertFalse(result.exists())
                    else:
                        self.assertEqual(result.read_bytes(), data)


if __name__ == "__main__":
    unittest.main()
