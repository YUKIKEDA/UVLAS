"""Translate the selected phase limit into directed load-disk radii."""
from flint import arb, acb, ctx
from hashlib import sha256
import json
from pathlib import Path
import sys

ctx.prec = 96
ratio = (arb(36008)*arb.pi()/180_000_000).sin()
records = []
for argument in sys.argv[1:]:
    data = Path(argument).read_bytes()
    result = json.loads(data)
    real, imag = result['loads'][1][1][1]
    magnitude = abs(acb(arb(real), arb(imag)))
    records.append(dict(case=result['case'], sha256=sha256(data).hexdigest(),
                        abs_archived_load=magnitude.str(20),
                        sufficient_disk_radius_nm=(magnitude*ratio).lower().str(21)))
if [r['case'] for r in records] != [[0,16,128],[0,32,128],[0,64,128]]:
    raise ValueError('Wrong fixed N128 evidence series')
print(json.dumps(dict(quantity='tail My/main-pitch', phase_limit_deg='0.036008',
                      relative_radius_lower=ratio.lower().str(21), observations=records), indent=2))
