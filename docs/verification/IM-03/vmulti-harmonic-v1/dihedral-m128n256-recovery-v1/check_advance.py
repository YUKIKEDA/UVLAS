"""Check exclusive launch, stale owners, incomplete input and handoff ordering."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import advance
import recover


class Chain(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.a, self.m = self.root/"age", self.root/"matrix"
        self.a.mkdir()
        self.m.mkdir()
        ticket = self.m/"ticket.json"
        recover.publish(ticket, dict(id="V-MULTI-D5-M128-N256-Q48",
            expected_sha256=recover.EXPECTED,
            script_sha256=recover.digest(advance.HERE/"recover.py"),
            wake_sha256=recover.WAKE, numpy=recover.np.__version__, block_rows=64))
        recover.publish(self.a/"owner.json", dict(matrix_owner=recover.digest(ticket),
            runner=recover.digest(advance.HERE/"age_blocks.py"),
            proof=recover.digest(advance.HERE/"age_proof.py"), group=16, target="3e-8", row_cap="1e-5"))
        self.commands = []

    def log(self, *args):
        self.commands.append(args[:2])

    def test_duplicate(self):
        with advance.exclusive(self.root):
            with self.assertRaises(BlockingIOError):
                advance.advance(self.root, self.log)
        self.assertFalse(self.commands)

    def test_corrupt(self):
        (self.a/"owner.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "belongs to another"):
            advance.advance(self.root, self.log)
        self.assertFalse(self.commands)

    def test_interrupted(self):
        with self.assertRaisesRegex(ValueError, "Interrupted"):
            advance.advance(self.root, self.log)
        self.assertFalse(self.commands)

    def test_order(self):
        (self.m/"archive.json").touch()
        (self.m/"q-half-48.npy").touch()
        (self.a/"summary.json").touch()
        for name in ["even", "defect", "actions"]:
            (self.root/name).mkdir()
        (self.root/"even/columns-complete.json").touch()
        (self.root/"defect/summary.json").touch()
        (self.root/"actions/observations.json").write_text(json.dumps(dict(rows=65536,
                                                                            observations=[0]*16)))
        advance.advance(self.root, self.log)
        self.assertEqual(self.commands, [("replay.sh", "verify"), ("prove.sh", "run"),
                                         ("solve.sh", "run"), ("solve.sh", "defect"),
                                         ("solve.sh", "actions")])

    def test_failed_check_stops_child(self):
        (self.m/"archive.json").touch()
        (self.m/"q-half-48.npy").touch()
        def fail(*args):
            self.log(*args)
            raise RuntimeError("invalid seal")
        with self.assertRaisesRegex(RuntimeError, "invalid seal"):
            advance.advance(self.root, fail)
        self.assertEqual(self.commands, [("replay.sh", "verify")])


if __name__ == "__main__":
    unittest.main()
