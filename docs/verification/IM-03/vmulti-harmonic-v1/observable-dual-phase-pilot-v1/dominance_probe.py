"""Look for exact archived-matrix counterexamples to unweighted dominance."""
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx
import numpy as np

ctx.prec=96


def exact(z):
    return acb(arb(float(z.real)),arb(float(z.imag)))


def candidates(matrix,span):
    rows=matrix.shape[0]
    cells=np.arange(rows).reshape(-1,span)
    left=cells[:,:span//2].ravel()
    right=cells[:,span//2:][:,::-1].ravel()
    selected=np.rint(np.linspace(0,len(left)-1,24)).astype(int)
    def score(row,diagonal):
        absolute=np.abs(row)
        return 2*absolute[diagonal]-np.sum(absolute)
    best_full=min((int(left[i]) for i in selected),key=lambda r:score(matrix[r],r))
    def even_part(i):
        a,b=left[i],right[i]
        return (matrix[a,left]+matrix[a,right]+matrix[b,left]+matrix[b,right])/2
    best_even=min(selected,key=lambda i:score(even_part(i),i))
    full=matrix[best_full]
    exact_even=[sum(exact(matrix[i,j]) for i in (left[best_even],right[best_even])
                    for j in (a,b))/2 for a,b in zip(left,right,strict=True)]
    return ((best_full,[exact(v) for v in full]),(int(best_even),exact_even))


def probe(path):
    matrix=np.load(path,mmap_mode='r',allow_pickle=False)
    results=[]
    for kind, (index,line) in zip(('full','even'),candidates(matrix,128),strict=True):
        diagonal=abs(line[index])
        off=sum(abs(z) for i,z in enumerate(line) if i!=index)
        margin=diagonal-off
        results.append(dict(space=kind,index=index,margin=str(margin),
                            rules_out_unweighted_strict_row_dominance=bool(margin.upper()<0)))
    return dict(rows=matrix.shape[0],results=results)


if __name__=='__main__':
    print(json.dumps([probe(Path(p)) for p in sys.argv[1:]],indent=2))
