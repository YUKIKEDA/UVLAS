"""Make two locked diagnostic inputs from the plate fixtures in a fresh directory."""

import hashlib
import json
import sys
from pathlib import Path


def encode(obj):
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode("ascii")


def prepare(fixtures, root, label, side, *, expected, si_expected):
    model = json.loads((fixtures / f"solve-flutter-{label}.json").read_bytes())
    si = json.loads((fixtures / f"solve-flutter-{label}.si").read_bytes())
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
    fixtures, root = map(Path, sys.argv[1:])
    root.mkdir()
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
