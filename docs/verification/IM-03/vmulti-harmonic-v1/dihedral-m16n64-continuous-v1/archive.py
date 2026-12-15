"""Archive both finite closed-wake kernels on the 5-degree joint grid."""
import argparse
import json
from pathlib import Path

import numpy as np

import assemble_positive as archive
import dihedral_wake

ANGLE=5
M,N=16,64


def main(repo,root,m,n):
    archive.M,archive.N=m,n
    archive.SIZE=2*m*n
    size=archive.SIZE
    archive.ROWS=tuple(sorted({0,n-1,size//4-1,size//2-n,size//2-1,
                               size//2,size*3//4-1,size-n,size-1}))
    archive.prepare(repo,ANGLE)
    ref,wings,q,normal,_,panels,ages,releases=archive.STATE
    rows=np.array(archive.ROWS)
    for label,core in (("ideal",0.),("positive",1e-5)):
        archive.CORE=core
        out=root/label
        out.mkdir(parents=True,exist_ok=True)
        static=ref.ring_projection(q[rows],normal[rows],panels,core)
        sampled,_,_=archive.form(rows)
        direct=[]
        other_rule=[]
        bad=[]
        for order,divisions in ((24,2),(48,4)):
            knots=ref.subdivide(ages,divisions)
            given=ref.additive_wake(q[rows],normal[rows],wings,core,knots,order)
            paired=dihedral_wake.reduced_wake(ref)(q[rows],normal[rows],wings,core,knots,order)
            mutant=dihedral_wake.reduced_wake(ref,reverse_terminal=True)(
                q[rows],normal[rows],wings,core,knots,order)
            complete=static.astype(np.complex128)
            complete[:,releases]+=given
            scale=np.linalg.norm(complete,axis=1)
            direct.append(float(np.max(np.linalg.norm(given-paired,axis=1)/scale)))
            other_rule.append(float(np.max(np.linalg.norm(complete-sampled,axis=1)/scale)))
            bad.append(float(np.min(np.linalg.norm(given-mutant,axis=1)/scale)))
        if max(direct)>1e-10 or min(bad)<1e-10:
            raise ValueError("Closed ring reference or reversed terminal check")
        sample=out/"sample.npy"
        np.save(sample,sampled,allow_pickle=False)
        data=archive.full(out,sample)
        data.update(case=[ANGLE,m,n],direct_rows=archive.ROWS,direct_relative=direct,
                    rule_relative=other_rule,reversed_terminal_relative=bad)
        with (out/"archive.json").open("x") as f:
            json.dump(data,f,indent=2)
            f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--small",action="store_true")
    a=p.parse_args()
    main(a.repo,a.out,*((2,8) if a.small else (M,N)))
