"""Exercise matrix resolution against a real conflicted index."""

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tools.qa import trace, trace_resolve


class ResolveTest(unittest.TestCase):
    def git(self, *args: str) -> bytes:
        return subprocess.check_output(["git", *args], cwd=self.root)

    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.matrix = self.root / "docs/quality/traceability.md"
        self.matrix.parent.mkdir(parents=True)
        self.other = self.root / "other"
        for name, value in (("REPO", self.root), ("MATRIX", self.matrix)):
            patcher = patch.object(trace, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        self.git("init", "-b", "main")
        self.git("config", "user.name", "Test")
        self.git("config", "user.email", "test@example.org")
        self.git("config", "commit.gpgSign", "false")
        self.git("config", "rerere.enabled", "false")
        self.other.write_bytes(b"original\n")
        self.commit("base")
        self.git("switch", "-c", "topic")
        self.commit("topic")
        self.git("switch", "main")

    def commit(self, label: str) -> None:
        self.matrix.write_bytes(label.encode() + b"\n")
        self.git("add", ".")
        self.git("commit", "-m", label)

    def conflict(self) -> None:
        self.commit("main")
        with self.assertRaises(subprocess.CalledProcessError):
            self.git("merge", "topic")
        self.assertTrue(self.git("ls-files", "-u"))

    def rejected(self) -> None:
        before = self.matrix.read_bytes(), self.git("ls-files", "-s")
        self.assertEqual(trace_resolve.main(), 1)
        self.assertEqual(before, (self.matrix.read_bytes(), self.git("ls-files", "-s")))

    def test_resolution(self) -> None:
        self.rejected()
        self.conflict()
        self.assertEqual(trace_resolve.main(), 0)
        self.assertFalse(self.git("ls-files", "-u"))
        self.assertEqual(trace.main(["check"]), 0)

    def test_dirty(self) -> None:
        self.conflict()
        extra = self.root / "untracked"
        extra.write_bytes(b"extra\n")
        self.rejected()
        self.git("add", "untracked")
        self.other.write_bytes(b"edited\n")
        self.rejected()
        self.git("add", "other")
        self.matrix.write_bytes(b"manual edit\n")
        self.rejected()

    def test_second_conflict(self) -> None:
        self.conflict()
        stages = self.git("ls-files", "-u").replace(b"docs/quality/traceability.md", b"other")
        subprocess.run(
            ["git", "update-index", "--index-info"], input=stages, cwd=self.root, check=True
        )
        self.rejected()

    def test_invalid_input(self) -> None:
        self.conflict()
        tests = self.root / "tests"
        tests.mkdir()
        (tests / "a.cpp").write_bytes(b'TEST_CASE("unknown", "[EIG-99]") {}\n')
        self.git("add", "tests")
        self.rejected()
