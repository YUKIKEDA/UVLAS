"""Use the frozen both-axis corner to check mixed changes of the lower rectangle."""
import json
from pathlib import Path
import sys

from compare_axes import comparison_inputs, obtain

repo, folder=map(Path,sys.argv[1:])
rel, manifest, frozen = comparison_inputs(repo)
base = {tuple(row['case']): row['loads'] for row in frozen['records']}
result={}
for angle in (0,5):
    low, high=base[angle,4,16],base[angle,8,32]
    def load(m, n):
        key = (angle, m, n)
        if angle == 0:
            hint = rel / f'd0-m{m}-n{n}.json'
            return obtain(repo / hint, key, manifest['artifacts'][hint.as_posix()])
        return obtain(folder / f'd5-m{m}-n{n}.json', key)

    chord, span = load(8, 16), load(4, 32)
    rows=[]
    for w in range(2):
        for q in range(2):
            for d in range(4):
                a,b,c,e=[complex(*entry[w][q][d]) for entry in (low,chord,span,high)]
                rows.append(abs(e-a-(b-a)-(c-a))/abs(e))
    result[angle]=dict(max_relative=max(rows),relative=rows)
print(json.dumps(result,indent=2,allow_nan=False))
