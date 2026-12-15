"""Frozen-geometry Gauss48 archives for the 5-degree axis candidates."""
import argparse
import json
from pathlib import Path

import numpy as np

import assemble_positive as assembly
import dihedral_wake

GRIDS=((32,64),(16,128),(8,64),(16,32),(8,32))


def main(repo,out,m,n):
    if (m,n) not in GRIDS:
        raise ValueError("Unplanned axis grid")
    assembly.M,assembly.N=m,n
    assembly.SIZE=2*m*n
    assembly.CORE=0.
    size=assembly.SIZE
    assembly.ROWS=tuple(sorted({0,n-1,size//4-1,size//2-n,size//2-1,
                               size//2,size*3//4-1,size-n,size-1}))
    assembly.prepare(repo,5)
    ref,wings,q,norm,_,panels,ages,te=assembly.STATE
    r=np.array(assembly.ROWS)
    out.mkdir(parents=True,exist_ok=True)
    static=ref.ring_projection(q[r],norm[r],panels,0.)
    sample,_,_=assembly.form(r)
    check=[]
    for order,pieces in ((24,2),(48,4)):
        partition=ref.subdivide(ages,pieces)
        direct=ref.additive_wake(q[r],norm[r],wings,0.,partition,order)
        weights=dihedral_wake.reduced_wake(ref)(q[r],norm[r],wings,0.,partition,order)
        wrong=dihedral_wake.reduced_wake(ref,reverse_terminal=True)(
            q[r],norm[r],wings,0.,partition,order)
        exact=static.astype(np.complex128)
        exact[:,te]+=direct
        scale=np.linalg.norm(exact,axis=1)
        error=float(np.max(np.linalg.norm(direct-weights,axis=1)/scale))
        rejected=float(np.min(np.linalg.norm(direct-wrong,axis=1)/scale))
        if not error<1e-10 or not rejected>1e-10:
            raise ValueError("Axis grid failed direct closure or terminal sign check")
        check.append(dict(order=order,direct_relative=error,reversed_terminal_relative=rejected,
                          rule_relative=float(np.max(np.linalg.norm(exact-sample,axis=1)/scale))))
    path=out/"sample.npy"
    with path.open("xb") as f:
        np.save(f,sample,allow_pickle=False)
    values=assembly.full(out,path)
    values.update(case=[5,m,n],direct_rows=assembly.ROWS,checks=check)
    with (out/"archive.json").open("x") as f:
        json.dump(values,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("m",type=int)
    p.add_argument("n",type=int)
    a=p.parse_args()
    main(a.repo,a.out,a.m,a.n)
