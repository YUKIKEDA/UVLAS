"""Make two locked diagnostic inputs from the plate fixtures in a fresh directory."""

import argparse
import hashlib
import json
from pathlib import Path


def encode(obj):
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode("ascii")


def prepare(fixtures, root, label, side, *, expected, si_expected, order=None):
    model = json.loads((fixtures / f"solve-flutter-{label}.json").read_bytes())
    si = json.loads((fixtures / f"solve-flutter-{label}.si").read_bytes())
    if order is not None:
        model["numerics"]["eigen"]["limits"]["maximum_order"] = order
    model["resources"].update(maximum_wall_seconds=10800, checkpoint_temporary_bytes=32 << 20)
    model["output"]["checkpoint"] = {
        "kind": "on",
        "every_steps": 1,
        "directory": "history",
        "retain": 5,
    }
    raw = encode(model)
    digest = hashlib.sha256(raw).hexdigest()
    si.update(source_byte_count=len(raw), source_sha256=digest)
    source = encode(si)
    if digest != expected or hashlib.sha256(source).hexdigest() != si_expected:
        raise ValueError(f"changed {side} Case or SI requirements")
    dest = root / side
    dest.mkdir()
    (dest / "case.json").write_bytes(raw)
    (dest / "source.si").write_bytes(source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("--eight-rows", action="store_true")
    args = parser.parse_args()
    fixtures, root = args.fixtures, args.root
    root.mkdir()
    if args.eight_rows:
        prepare(
            fixtures,
            root,
            "refined-wide-search",
            "coarse",
            order=1028,
            expected="9c5d50fa1f94eb6a1e1feca4ea64aa4f65a99386e8b3468506909513683e9873",
            si_expected="4d1988b24a3d8711f09d5bdb2e3f0a10dc017fe1aac55ea04b8b6493c2bbd18a",
        )
        prepare(
            fixtures,
            root,
            "quarter-wide-search",
            "fine",
            expected="6374e0443591adfc9de7863c543fcd121d2ee885542a4439ebb388caeedf2834",
            si_expected="43e449fdf381d8d6759a7b6e27cd3cd32ff6fde0e30d68a1346c75cfc4e6edc7",
        )
        raise SystemExit(0)
    prepare(
        fixtures,
        root,
        "wide-search",
        "coarse",
        expected="3625b410b9e7a029ad2aa70b02fa3d5db815dfa047a54f9cec90837009503ba2",
        si_expected="b690a2e731ee243676be35b14534ff7df2f40aedad1525ce7d9187f31b5742f8",
    )
    prepare(
        fixtures,
        root,
        "refined-wide-search",
        "fine",
        expected="2c2616351a5a3b619e7f816edf7cca05176e77bd78bdb9eb3ad4848182a66881",
        si_expected="162298c6482ee11ad11d9f9ce7ca53fa5f1178674cfacacec819cfd5cc5a13aa",
    )
