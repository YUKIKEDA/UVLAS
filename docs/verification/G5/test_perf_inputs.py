"""Independent A5 literals, coverage controls and live-set arithmetic."""

import hashlib
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import perf_inputs as p

FIXED = [
    (16, 4),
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


class Inputs(unittest.TestCase):
    def test_artifacts(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root) / "inputs"
            subprocess.run([sys.executable, "-B", p.__file__, str(out)], check=True)
            manifest = json.loads((out / "digests.json").read_bytes())
            self.assertEqual(
                manifest, json.loads(Path(__file__).with_name("digests.json").read_bytes())
            )
            self.assertEqual(len(manifest), 15)
            for name, digest in manifest.items():
                path = Path(p.__file__) if name == "generator" else out / name
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest)
            plan = json.loads((out / "input.json").read_bytes())
            self.assertEqual(plan["a5_sha256"], hashlib.sha256(p.A5.read_bytes()).hexdigest())
            panels = json.loads((out / "air.json").read_bytes())
            self.assertEqual(len(panels), 5000)
            self.assertEqual(
                {tuple(x) for x in panels},
                {
                    (name, i, ns, j, nc)
                    for name, ns, nc in (("main", 100, 40), ("tail", 50, 20))
                    for i in range(ns)
                    for j in range(nc)
                },
            )
            candidates = plan["candidates"]
            self.assertEqual([tuple(item["span_chord"]) for item in candidates], FIXED)
            for i, (s, c) in enumerate(FIXED, 1):
                rows = json.loads((out / f"patches-{i:02}.json").read_bytes())
                # Independent bounding ratios per direction, not estimated DOFs.
                tail_s, web_s, depth = {
                    16: (7, 17, 1),
                    24: (11, 25, 1),
                    32: (14, 34, 1),
                    48: (21, 50, 2),
                    64: (27, 67, 2),
                }[s]
                tail_c, r1, r2, r3 = {4: (4, 6, 5, 5), 6: (5, 9, 8, 7), 8: (7, 12, 10, 9)}[c]
                expected = {
                    "main": [s, c],
                    "tail": [tail_s, tail_c],
                    "web": [web_s, depth],
                    "rib1": [r1, depth],
                    "rib2": [r2, depth],
                    "rib3": [r3, depth],
                }
                self.assertEqual(candidates[i - 1]["patches"], expected)
                self.assertEqual(candidates[i - 1]["beam_segments"], s)
                cells = {
                    (surface, a, m, b, n)
                    for surface, (m, n) in expected.items()
                    for a in range(m)
                    for b in range(n)
                }
                self.assertEqual(len(rows), len(cells))
                self.assertSetEqual({tuple(row) for row in rows}, cells)

    def test_material_and_geometry(self):
        model = p.model()
        self.assertEqual(model["skin"]["angles_deg_bottom_up"], [0, 45, -45, 90, 90, -45, 45, 0])
        skins = model["skins"]
        self.assertEqual([8 * wing["ply_m"] for wing in skins.values()], [0.001, 0.0006])
        self.assertEqual([wing["air_chord_span"] for wing in skins.values()], [[40, 100], [20, 50]])
        self.assertEqual(
            model["air"]["initial_speed"], [5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70]
        )
        self.assertEqual(len(model["air"]["initial_speed"]) + model["air"]["additional_max"], 48)
        # Sylvester test on the normal compliance block normalized by diagonal entries.
        e1, e2, e3 = model["skin"]["E123"]
        n12, n13, n23 = model["skin"]["nu12_13_23"]
        a, b, c = n12 * math.sqrt(e2 / e1), n13 * math.sqrt(e3 / e1), n23 * math.sqrt(e3 / e2)
        self.assertGreater(min(e1, e2, e3, *model["skin"]["G12_13_23"]), 0)
        self.assertGreater(1 - a * a, 0)
        self.assertGreater(1 - a * a - b * b - c * c - 2 * a * b * c, 0)
        self.assertEqual(model["beam"]["offset_z"], -0.0125)
        self.assertEqual(model["ribs"]["y"], (0.3, 0.6, 0.9))
        self.assertEqual(
            model["structural_cases"],
            {"gravity": [0, 0, -9.80665], "current_normal": 10, "dead_reference": [0, 0, 10]},
        )

    def test_prepare_order(self):
        for bound in (95000, 105000):
            self.assertEqual(
                p.select(iter([(16, 4, 94999), (16, 6, 105001), (16, 8, bound)])), (16, 8)
            )
        for invalid in (
            [],
            [(16, 6, 100000)],
            [(16, 4, 1), (16, 4, 95000)],
            [(16, 4, True)],
            [(a, b, 105001) for a, b in FIXED],
        ):
            with self.assertRaises(ValueError):
                p.select(iter(invalid))


class Memory(unittest.TestCase):
    def setUp(self):
        self.values = dict.fromkeys(p.REQUIRED, 1)
        self.values.update(D=100000, L=2, H=800000, K=10)

    def test_simultaneous_storage(self):
        result = p.ledger(self.values)
        self.assertEqual(result["bytes"]["bound_matrix"], 200000000)
        # No PG factorization or wake during preparation. Four disjoint inputs.
        self.assertEqual(result["live_bytes"]["prepare"], 4)
        # Parent state plus retained arrays. 2 * (101+51) points, 2 * 150 spans.
        parent = 304 * 24 + 300 * 8 + 4 * 16 + 604 * 8 + 5000 * 32 + 100000 * 32
        self.assertEqual(result["live_bytes"]["save"], parent + 6)
        air = 400000000 + 40000 + 6000000 + 5212 * 48 + 5000 * 72
        trial = 304 * 48 + 300 * 8
        common = parent + air + trial + 9
        self.assertEqual(
            list(result["live_bytes"].values())[1:6],
            [common, common + 1, common + 2, common + 3 + 128000000, common + 1],
        )
        self.assertEqual(result["peak_bytes"], common + 3 + 128000000)
        self.assertLess(result["peak_bytes"], sum(result["bytes"].values()))
        self.values["prepare_bytes"] = 24 * 2**30 - 3
        self.assertFalse(p.ledger(self.values)["exceeds_process_cap"]["32GB"])
        self.values["prepare_bytes"] += 1
        self.assertEqual(
            p.ledger(self.values)["exceeds_process_cap"], {"64GB": False, "32GB": True}
        )
        self.values["prepare_bytes"] = 48 * 2**30
        self.assertTrue(p.ledger(self.values)["exceeds_process_cap"]["64GB"])

    def test_refuse_unknown_capacity(self):
        for bad in (
            {"D": 94999},
            {"L": 1},
            {"K": 800001},
            {"other_bytes": 0},
            {"D": 1.0},
            {"extra": 1},
        ):
            with self.assertRaises(ValueError):
                p.ledger(self.values | bad)
        with self.assertRaises(OverflowError):
            p.ledger(self.values | {"H": 2**62})
        del self.values["factor_bytes"]
        with self.assertRaises(ValueError):
            p.ledger(self.values)


if __name__ == "__main__":
    unittest.main()
