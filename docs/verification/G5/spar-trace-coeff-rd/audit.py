"""Check the original integer trace artifacts and distinguish index and value widths."""

import hashlib
import json
import sys
from pathlib import Path

from interface import read

work = Path(sys.argv[1])
base = Path()
for rec in json.loads((base / "prepared.json").read_text()):
    if hashlib.sha256((work / rec["id"]).read_bytes()).hexdigest() != rec["sha256"]:
        raise ValueError("unexpected prepared trace")
for line in (base / "interfaces.txt").read_text().splitlines():
    i, n, d, count, index_width = map(int, line.split())
    data = read(work / f"{i}-{n}-{d}.common")
    width = max((k.bit_length() for col in data for k in col), default=0)
    if len(data) != count or width != index_width:
        raise ValueError("unexpected interface summary")
    bits = max((abs(v).bit_length() for col in data for v in col.values()), default=0)
    print(i, n, d, count, width, bits)
