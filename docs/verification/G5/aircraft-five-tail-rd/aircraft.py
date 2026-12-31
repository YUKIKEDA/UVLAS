"""Collect both clamped components and test the full reduced mass action."""

import hashlib
import json
import sys
from pathlib import Path

import join
import numpy as np
from coupled import case


def run(dest, main, source):
    case(source / "plate-inputs/five")
    raw = hashlib.sha256((main / "fields.npz").read_bytes()).hexdigest()
    assert raw == "98af70f51b713ea8c2f7bbf43c06425d9800f6b3ffbcb23e31ce5de79e0520c0"
    assert (main / "fields.json").read_bytes() == Path(
        "../aircraft-five-assembly-rd/fields.json"
    ).read_bytes()
    wing = {}

    def capture(frame, event, value):
        if event == "return" and frame.f_code is join.run.__code__ and value is not None:
            local = frame.f_locals
            wing["u"] = np.r_[local["u"], local["z"].ravel()]
            wing["v"] = np.r_[local["force"], local["inner"].ravel()]

    sys.setprofile(capture)
    try:
        first = join.run(main)
    finally:
        sys.setprofile(None)
    second = json.loads((dest / "tail.json").read_text())
    assert first["passed"] and second["passed"]
    with np.load(dest / "tail.npz") as tail:
        u = np.r_[wing["u"], tail["u"]]
        v = np.r_[wing["v"], tail["v"]]
    assert len(wing["u"]) == 84051 and u.shape == v.shape == (98937,)
    assert np.isfinite(u).all() and np.isfinite(v).all()
    np.savez(dest / "vectors.npz", u=u, v=v)
    direct = first["reference"].sum() + second["direct"][0][1][1]
    value = u @ v
    total = first["kg"] + second["kg"]
    target = 1.0223259527509772 + float(second["reference20"][1])
    limit = 1e-9 + 1e-5 * abs(direct)
    ratio = abs(value - direct) / limit
    rel = abs(total / target - 1)
    omit = abs(wing["u"] @ wing["v"] - direct) / limit
    return {
        "components": len(u),
        "kg": total,
        "relative": rel,
        "main": first["total"],
        "tail": second["work"][0][1][1],
        "work": value,
        "direct": direct,
        "ratio": ratio,
        "omit_tail": omit,
        "detected": bool(omit > 1),
        "passed": bool(rel <= 1e-8 and ratio <= 1),
    }


if __name__ == "__main__":
    result = run(*map(Path, sys.argv[1:]))
    print(json.dumps(result, allow_nan=False, indent=2))
    raise SystemExit(not result["passed"])
