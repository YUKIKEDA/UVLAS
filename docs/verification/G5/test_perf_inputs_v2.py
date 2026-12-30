"""A5-06: compare both fixed sequences and reject skipped or reordered candidates."""

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import perf_inputs_v2 as mesh

HERE = Path(__file__).parent
FIXED = [
    (16, 4),
    (16, 5),
    (16, 6),
    (16, 8),
    (24, 4),
    (24, 6),
    (24, 8),
    (32, 4),
    (32, 6),
    (32, 8),
    (48, 8),
    (64, 8),
]


class Revision(unittest.TestCase):
    def test_artifacts(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "inputs"
            mesh.generate(out)
            manifest = json.loads((out / "digests.json").read_bytes())
            self.assertEqual(manifest, json.loads((HERE / "digests-v2.json").read_bytes()))
            self.assertEqual(len(manifest), 17)
            for path in out.iterdir():
                if path.name != "digests.json":
                    self.assertEqual(
                        hashlib.sha256(path.read_bytes()).hexdigest(), manifest[path.name]
                    )
            prior = json.loads((HERE / "digests.json").read_bytes())
            self.assertEqual(manifest["base_generator"], prior["generator"])
            for name in ("air.json", "storage.json", "patches-01.json"):
                self.assertEqual(manifest[name], prior[name])
            for i in range(2, 12):
                self.assertEqual(
                    manifest[f"patches-{i + 1:02}.json"], prior[f"patches-{i:02}.json"]
                )
            data = json.loads((out / "input.json").read_bytes())
            self.assertEqual(data["version"], "PERF-FL-01/2")
            self.assertEqual(
                data["mesh_revision_sha256"], hashlib.sha256(mesh.REVISION.read_bytes()).hexdigest()
            )
            self.assertEqual(data["model"], json.loads(json.dumps(mesh.base.model())))
            self.assertEqual(
                [(i["ordinal"], *i["span_chord"]) for i in data["candidates"]],
                [(i, s, c) for i, (s, c) in enumerate(FIXED, 1)],
            )
            grid = {
                "main": [16, 5],
                "tail": [7, 5],
                "web": [17, 1],
                "rib1": [8, 1],
                "rib2": [7, 1],
                "rib3": [6, 1],
            }
            added = data["candidates"][1]
            self.assertEqual(added["patches"], grid)
            self.assertEqual(added["beam_segments"], 16)
            rows = json.loads((out / "patches-02.json").read_bytes())
            self.assertEqual(len(rows), 153)
            self.assertEqual(
                {tuple(row) for row in rows},
                {
                    (part, i, m, j, n)
                    for part, (m, n) in grid.items()
                    for i in range(m)
                    for j in range(n)
                },
            )

    def test_selection(self):
        for limit in (95000, 105000):
            for i, target in enumerate(FIXED):
                rows = [
                    (*pair, 94999 if j % 2 == 0 else 105001) for j, pair in enumerate(FIXED[:i])
                ]
                self.assertEqual(mesh.select(iter([*rows, (*target, limit), (0, 0, 0)])), target)
        for rows in (
            [],
            [(16, 4, 94999), (16, 6, 100000)],
            [(16, 4, 94999), (16, 5, True)],
            [(16, 4, 94999), (16, 5.0, 100000)],
            [(*pair, 105001) for pair in FIXED],
        ):
            with self.assertRaises(ValueError):
                mesh.select(iter(rows))


if __name__ == "__main__":
    unittest.main()
