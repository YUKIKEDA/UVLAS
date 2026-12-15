"""Negative controls for the exact fallback threshold and saved row ownership."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

import age_blocks
import age_proof


class AgeChecks(unittest.TestCase):
    def setUp(self):
        self.record = json.loads(Path(__file__).with_name("age-probe.json").read_bytes())["records"][0]

    def test_reject_non_depth_error(self):
        failure = ValueError("box input")
        failure.__cause__ = ValueError("Missing positive separation for 3D source box")
        with self.assertRaisesRegex(ValueError, "box input"):
            age_proof.split_box(None, (0, [], "box", None), failure)

    def test_never_retry_individual_failure(self):
        failure = ValueError("individual input")
        failure.__cause__ = ValueError("Uncertified near age subdivision: [0, 1]")
        with self.assertRaisesRegex(ValueError, "individual input"):
            age_proof.split_box(None, (0, [], "individual", None), failure)

    def test_mirror_remainder_coverage_and_allowance(self):
        self.assertEqual(age_proof.row_bounds(self.record), self.record["l1_upper"])
        for field, change in [
            ("mirror", 27146),
            ("near_box_columns", 495),
            ("dynamic_plus_addition_l1_upper", ["0", "0"]),
            ("static", ["1e-5", "0"]),
        ]:
            with self.subTest(field=field):
                altered = deepcopy(self.record)
                altered[field] = change
                with self.assertRaises(ValueError):
                    age_proof.row_bounds(altered)

    def test_missing_original_rows(self):
        with self.assertRaisesRegex(ValueError, "missing original receiver"):
            age_blocks.validate([self.record], 0)


if __name__ == "__main__":
    unittest.main()
