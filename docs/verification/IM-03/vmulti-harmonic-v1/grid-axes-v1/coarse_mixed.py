"""Mixed increment at the lower spatial rectangle, from its four corners."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from refine_grid import FROZEN_SHA

folder, frozen_path = map(Path, sys.argv[1:])
raw = frozen_path.read_bytes()
assert sha256(raw).hexdigest() == FROZEN_SHA
points = ((8,32), (4,32), (8,16))
loads = {key: json.loads((folder/f'd0-m{key[0]}-n{key[1]}.json').read_text())['loads']
         for key in points}
loads[4,16] = next(row['loads'] for row in json.loads(raw)['records'] if row['case'] == [0,4,16])
relative = []
for wing in range(2):
    for quantity in range(2):
        for drive in range(4):
            def value(m,n):
                return complex(*loads[m,n][wing][quantity][drive])
            fine = value(8,32)
            mixed = fine-value(4,32)-value(8,16)+value(4,16)
            relative.append(abs(mixed)/abs(fine))
print(json.dumps(dict(frozen_sha256=FROZEN_SHA, coarse_mixed=[4,16,8,32],
                      max_relative=max(relative),relative=relative),indent=2))
