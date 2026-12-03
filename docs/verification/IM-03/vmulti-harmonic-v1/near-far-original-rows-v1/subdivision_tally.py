"""Count which near columns would move to low-order quadrature with smaller boxes."""
import json
from pathlib import Path
import sys

import certify_phase as phase
from near_far_rows import M,N,ROWS,certified_rule,finite_geometry,span_blocks


def tally(q,block,ages,width):
    return sum(len(block[s:s+width]) for s in range(0,len(block),width)
               if certified_rule(q,[(a,b) for _,a,b in block[s:s+width]],ages) is None)


def main(repo):
    _,_,release,points=phase.geometry(M,N)
    ages=finite_geometry(repo)
    data=[]
    for i in ROWS:
        q=points[i]
        boxes=[block for _,_,block in span_blocks(release)
               if certified_rule(q,[(a,b) for _,a,b in block],ages) is None]
        counts=[sum(tally(q,block,ages,width) for block in boxes) for width in (16,8,4,2,1)]
        if counts[0]!=16*len(boxes) or any(a<b for a,b in zip(counts[:-1],counts[1:],strict=True)):
            raise ValueError('Near fallback count increased under subset refinement')
        data.append(dict(row=i,remaining_direct_columns_by_width=counts))
    print(json.dumps(dict(scope='Analytic eligibility only; no extra quadrature or rows executed.',
                          widths=[16,8,4,2,1],rows=data,
                          totals=[sum(r['remaining_direct_columns_by_width'][j] for r in data) for j in range(5)]),indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
