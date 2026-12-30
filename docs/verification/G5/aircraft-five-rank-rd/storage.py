"""Check the two CSR layouts, nodal substitution and reduced dimension."""

import hashlib
import json
import sys
from pathlib import Path

import mesh
import numpy as np
from tensor import slots


def load(path):
    return json.loads(path.read_text())


def pack(work, base):
    data = load(work / f"{base}.json")
    n = data["local"]
    r = data["rank"]
    z = data["active"]
    assert data["free"] == n - r
    path = work / f"{base}.bin"
    assert path.stat().st_size == (2 * n + r + 1 + 2 * z) * 8
    raw = path.read_bytes()
    items = np.frombuffer(raw, dtype="<u8")
    selected = items[:n]
    order = items[n : 2 * n]
    ptr = items[2 * n : 2 * n + r + 1].astype(np.int64)
    cols = items[-2 * z : -z]
    values = items[-z:].view("<f8")
    assert np.array_equal(np.sort(order), np.arange(n))
    assert np.unique(selected).size == n
    assert ptr[0] == 0 and ptr[-1] == z and np.all(np.diff(ptr) > 0)
    assert np.max(cols) < n and np.all(np.isfinite(values)) and np.all(values)
    assert np.all(np.maximum.reduceat(abs(values), ptr[:-1]) == 1)
    assert len(np.unique(cols[cols < r])) == r
    rows = np.repeat(np.arange(r), np.diff(ptr))
    assert np.all((np.diff(rows) > 0) | (cols[1:] > cols[:-1]))
    return {
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "max_width": int(np.max(np.diff(ptr))),
        "min_scaled": float(np.min(abs(values))),
        "dense": 8 * n * (n - r),
    }


def run(work):
    raw = Path("../aircraft-five-rd")
    trial = load(raw / "result.json")

    def pair(name):
        return list(map(int, (work / name).read_text().strip().split(",")))

    extra = []
    overlap = []
    for start in (10, 30, 50):
        index, value = pair(f"part{start}.csv")
        assert index == start
        extra.append(value)
        shares = pair(f"shared{start}.csv")
        assert len(shares) == 2 and max(shares) <= value
        overlap.extend(shares)
    rank = sum(trial["parts"]) + sum(extra) - sum(overlap)
    assert pair("all.csv") == [0, rank]
    assert rank == trial["rank_lower"]
    attach = load(work / "check.json")
    assert attach["fixed"] == attach["open"]
    c = attach["fixed"]["lower"]
    assert c["pg"] == 45 and c["z"] == 28 and c["combined"] == 69
    main = load(work / "coupled.json")
    tail = load(work / "tail.json")
    assert main["local"] == trial["main"] + 4 and main["rank"] == rank + c["pg"]
    assert 3 * tail["free"] == trial["components"]["tail"]
    auxiliary = np.setdiff1d(mesh.SKIN[mesh.SKIN >= 0], mesh.MISSING)
    shared = mesh.SKIN[1:5, :7, 0].ravel()
    other = np.setdiff1d(auxiliary, shared)
    assert len(other) == 12500
    power = np.repeat(np.arange(1, 5), 7)[:, None] ** np.arange(1, 5)
    assert np.all(power == power.reshape(4, 7, 4)[:, 0:1].repeat(7, axis=1).reshape(28, 4))
    vertical = [slots(n) for n in load(raw / "ribs.json")["members"]]
    internal = sum(int(v.max()) + 1 for v in vertical)
    assert internal * 3 == trial["components"]["vertical"]
    d = 96 + 3 * (len(other) + internal + main["free"] + tail["free"])
    assert d == trial["upper"] - 3 * c["combined"]
    result = {key: pack(work, key) for key in ("coupled", "tail")}
    aux = mesh.SKIN.nbytes + other.nbytes + power.nbytes
    vbytes = sum(v.nbytes for v in vertical)
    size = sum(item["bytes"] for item in result.values()) + aux + vbytes
    return {
        "dofs": d,
        "rank": rank,
        "extra": extra,
        "overlap": overlap,
        "main": d - 3 * tail["free"],
        "layouts": result,
        "auxiliary": aux,
        "vertical": vbytes,
        "bytes": size,
        "vector": 8 * d,
        "square": 8 * d * d,
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
