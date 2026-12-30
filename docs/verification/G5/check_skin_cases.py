"""Bound the frame conversion in separate local A5-04 exterior Case files."""

import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path


def exact(v):
    return Q(int(v["numerator"]), int(v["denominator"]))


def check(root, wing, i, j):
    path = root / f"skin-{wing}-{i}-{j}.json"
    raw = path.read_bytes()
    requirements = json.loads(path.with_suffix(".si").read_bytes())
    assert len(requirements["quantities"]) == 631
    assert requirements["source_byte_count"] == len(raw)
    assert requirements["source_sha256"] == hashlib.sha256(raw).hexdigest()
    pg = json.loads(raw, parse_float=Q)["model"]["geometry"][0]

    main = wing == "main"
    dy = Q(3, 40) if main else Q(1, 14)
    y = i * dy
    c = Q(2, 5) - y / 6 if main else Q(4, 25) - Q(12, 125) * y
    a = c * j / 4
    slope = Q(float.fromhex("0x1.74b49cf3902d4p-2" if main else "0x1.665a8349d55e1p-4"))
    x = (0 if main else Q(6, 5)) + slope * y + a
    z = y / 25 + a * (c - a) / 5 if main else Q(3, 20) + a * (c - a) / 10
    origin = pg["frame"]["origin"]
    assert pg["frame"]["rotation"] == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    error = max(abs(u - v) for u, v in zip(origin, [x, y, z], strict=True))
    length_error = abs(pg["reference_length"] - dy)
    # The domain is contained in [0,1]^2. Bound every monomial by 1.
    scale = max(
        1,
        sum(abs(exact(pg[k])) for k in ("x0", "width", "skew")),
        sum(abs(exact(t["coefficient"])) for t in pg["coefficients"]),
    )
    return error, length_error, error + length_error * scale


def main():
    root = Path(sys.argv[1])
    # Preserve the byte sequences of the measured inputs separately from
    # their semantic checks. Canonical order is lexical, including row 10.
    for suffix, digest in (
        ("json", "58dfec4d7a3fd12e4700281ed23410389205021bc74370de1e649283184a0bdc"),
        ("si", "205dfff326ac6d4987f773103f619eade724aa2edfa36bd21c9e0beb16da589d"),
    ):
        files = sorted(root.glob(f"skin-*.{suffix}"))
        assert len(files) == 92
        aggregate = hashlib.sha256()
        for path in files:
            aggregate.update(path.read_bytes())
        assert aggregate.hexdigest() == digest
    for wing, rows in (("main", 16), ("tail", 7)):
        values = [check(root, wing, i, j) for i in range(rows) for j in range(4)]
        print(wing, len(values), *(max(column) for column in zip(*values, strict=True)))


if __name__ == "__main__":
    main()
