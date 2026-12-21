"""IO4-01, IO4-02, CS-03. Verify the Python snapshot through its public SI binding."""

import hashlib
import json
import sys
import unittest
from decimal import Decimal, localcontext
from pathlib import Path

import uvlas

EXAMPLES = Path(__file__).resolve().parents[2] / "docs/specs/foundation/case-schema-examples.json"


def source(v):
    """Independent Python oracle using decimal's exact conversion from binary64."""
    if isinstance(v, dict):
        return "{" + ",".join(source(key) + ":" + source(val) for key, val in v.items()) + "}"
    if isinstance(v, list):
        return "[" + ",".join(source(item) for item in v) + "]"
    if isinstance(v, float):
        exact = Decimal(v)
        sign, digits, power = exact.as_tuple()
        if power == 0:
            return f"{exact:.1f}"
        return ("-" if sign else "") + "".join(map(str, digits)) + f"e{power}"
    if isinstance(v, Decimal):
        token = str(v).lower()
        return token if "." in token or "e" in token else token + ".0"
    return json.dumps(v, ensure_ascii=False)


def case():
    return json.loads(EXAMPLES.read_bytes())["schema_examples"]["structural_static"]


class Snapshot(unittest.TestCase):
    def check_bytes(self, document):
        expected = source(document).encode()
        result = uvlas.case_from_dict(document)
        self.assertTrue(result.ok)
        answer = uvlas.si_catalog(result.value)
        self.assertTrue(answer.ok)
        fields = json.loads(answer.value)
        self.assertEqual(fields["source_byte_count"], len(expected))
        self.assertEqual(fields["source_sha256"], hashlib.sha256(expected).hexdigest())
        return result.value, answer.value

    def reject(self, value, code):
        result = uvlas.case_from_dict(value)
        self.assertFalse(result.ok)
        self.assertEqual(result.failure.code, code)
        if code == uvlas.FailureCode.ResourceExceeded:
            self.assertEqual(result.failure.operation, "python.snapshot")

    def test_exact_numbers_and_immutable_source(self):
        data = case()
        shared = ["荷重", '\x01\b\f\n\r\t\x1f\\"~/']
        data["provenance"] = {
            "description": "高さ\0と長さ",
            "references": shared,
            "assumptions": shared,
        }
        point = data["observations"][0]["point"]
        point["coordinates"] = [0.1, -0.0, float.fromhex("0x1p-1074")]
        data["observations"][0]["comparison"]["window"] = [float(2**63), 2**63]
        owner, raw = self.check_bytes(data)
        _, reverse = self.check_bytes(dict(reversed(data.items())))
        self.assertNotEqual(raw, reverse)
        shared.clear()
        point.clear()
        data.clear()
        self.assertEqual(uvlas.si_catalog(owner).value, raw)

    def test_decimal_context_and_decimal_type(self):
        data = case()
        data["observations"][0]["point"]["coordinates"] = [
            Decimal("-0"),
            Decimal("0.1234567890123456789012300"),
            Decimal("1.23e-46"),
        ]
        with localcontext() as ctx:
            ctx.prec = 1
            for ctx.capitals in (0, 1):
                self.check_bytes(data)
        data["resources"]["threads"] = Decimal(1)
        self.reject(data, uvlas.FailureCode.InvalidInput)

    def test_invalid_graph_and_values(self):
        class UntrustedDecimal(Decimal):
            def __str__(self):
                raise AssertionError("must reject this type before conversion")

        class UntrustedDict(dict):
            pass

        class Duplicate(str):
            __hash__ = object.__hash__
            __eq__ = object.__eq__

        data = case()
        data[Duplicate("schema")] = data["schema"]
        self.reject(data, uvlas.FailureCode.InvalidInput)
        self.reject(UntrustedDict(case()), uvlas.FailureCode.InvalidInput)
        direct = {}
        direct["self"] = direct
        via_list = []
        via_list.append({"cycle": via_list})
        for value in (
            direct,
            via_list,
            {1: 0},
            (1,),
            "\ud800",
            float("inf"),
            float("-inf"),
            float("nan"),
            Decimal("NaN"),
            Decimal("sNaN"),
            Decimal("Infinity"),
            UntrustedDecimal(1),
        ):
            with self.subTest(kind=type(value).__name__):
                self.reject({"x": value}, uvlas.FailureCode.InvalidInput)
        self.check_bytes(case())

    def test_resource_bounds(self):
        data = case()
        data["provenance"] = {"description": "é" * 32768, "references": [], "assumptions": []}
        self.check_bytes(data)
        data["provenance"]["description"] += "x"
        self.reject(data, uvlas.FailureCode.ResourceExceeded)
        deep = 0
        for _ in range(128):
            deep = [deep]
        for value in (
            deep,
            "あ" * 22000,
            10**1024,
            Decimal("8" * 1023),
            Decimal("9" * 10000),
            [None] * 262144,
            ["x" * 65536] * 128,
        ):
            with self.subTest(kind=type(value).__name__):
                self.reject({"x": value}, uvlas.FailureCode.ResourceExceeded)
        previous = sys.get_int_max_str_digits()
        try:
            sys.set_int_max_str_digits(640)
            self.reject({"x": 10**700}, uvlas.FailureCode.Nonfinite)
            self.reject({"x": 10**1023}, uvlas.FailureCode.Nonfinite)
        finally:
            sys.set_int_max_str_digits(previous)


if __name__ == "__main__":
    unittest.main()
