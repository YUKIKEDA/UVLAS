import hashlib
import json
import re
import runpy
import sys
from decimal import Decimal
from pathlib import Path

root = Path(sys.argv[1])
src = root / "docs/verification/IM-02/chrono-axial/input"
w = runpy.run_path(
    str(root / "docs/verification/IM-06/check-static-observation-example.py")
)
case = (src / "case.json").read_text()
p = Decimal(-1) / 2**21
force = -p / 50
case = re.sub(
    r'"spatial":\{"kind":"constant","value":\[[^\]]+\]',
    f'"spatial":{{"kind":"constant","value":[0,0,{p:f}]',
    case,
).replace("[0.75,0.25,0.5]", "[1,0.5,0]")
obs = json.loads((src / "observations.json").read_bytes())
obs["condition_sha256"] = w["condition"](w["read_json"](case.encode()))
a, b = obs["observations"]
a["observation"]["point"]["coordinates"] = [1, 0.5, 0]
for row, values in [
    (a, json.loads(Path("n4.json").read_text())["tip"]),
    (b, [0, 0, float(force), float(-force / 2), float(force), 0]),
]:
    for item, value in zip(row["components"], values, strict=True):
        item["value"] = value
raw = json.dumps(obs, separators=(",", ":")).encode()
Path("observations.json").write_bytes(raw)
case = case.replace(
    hashlib.sha256((src / "observations.json").read_bytes()).hexdigest(),
    hashlib.sha256(raw).hexdigest(),
).encode()
Path("case.json").write_bytes(case)
req = json.loads((src / "requirements.json").read_bytes())
req.update(source_byte_count=len(case), source_sha256=hashlib.sha256(case).hexdigest())
Path("requirements.json").write_text(json.dumps(req, separators=(",", ":")))
