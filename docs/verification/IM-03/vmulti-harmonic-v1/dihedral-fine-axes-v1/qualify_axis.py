"""Carry the whole-row ideal-axis proof into a finite-grid observation disk."""
import argparse
from pathlib import Path
import json

from flint import arb
import numpy as np
from hashlib import sha256

import certify_dihedral as geometry
import certify_phase as phase
import tail_dihedral as tail
import combine_positive as bound
import dual_dihedral as dual
import positive_observations as observe

BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")


def qualify(repo,root):
    archive=bound.read(root/"ideal"/"archive.json")
    _,m,n=archive["case"]
    observe.M,observe.N,observe.SIZE=m,n,2*m*n
    data=geometry.geometry(repo,m,n)
    saved=repo/BASE/"dihedral-axis-extension-v1"/f"d5-m{m}-n{n}.json"
    earlier=bound.read(saved)["loads"] if saved.is_file() else None
    if (m,n)==(8,32):
        fixture=bound.read(repo/dual.FROZEN)
        earlier=next(row["loads"] for row in fixture["records"] if row["case"]==[5,m,n])
    duals=dual.receipt(root,"ideal",data,None)
    error=dual.operator(root,"ideal",duals)
    k=bound.upper(duals["inverse"]["original_upper"])
    result=[]
    for observation in duals["residuals"]["observables"]:
        c,r=bound.observation(observation,k,error)
        result.append(dict(wing_quantity=observation["wing_quantity"],drive=observation["drive"],
                           center=observe.rz(c),radius=str(r)))
    archived_check=None
    if earlier is not None:
        pairs=np.array(earlier).reshape((16,2))
        worst=arb(0)
        for row,raw in zip(result,pairs,strict=True):
            c=bound.complex_ball(row["center"])
            deviation=abs(c-observe.ez(complex(*raw))).upper()
            if not deviation<=arb(row["radius"]).lower():
                raise ValueError("Earlier stored observation missed the certified disk")
            worst=max(worst,(deviation/abs(c).lower()).upper())
        archived_check=str(worst)
    _,points,_,topology,b,l,*_=data
    a=observe.raw(root/"ideal"/"q-positive-48.npy",duals["archive_sha256"])
    x,z,_=observe.candidates(a,b,l)
    owner=sha256(x.astype("<c16",copy=False).tobytes()+z.astype("<c16",copy=False).tobytes()).hexdigest()
    if owner!=duals["residuals"]["controlled_candidates_sha256"]:
        raise ValueError("Tail weights do not own the same certified axis solution")
    rows=tail.tail_rows(points,topology.release)
    widths=[sum(row).upper() for row in rows]
    te=[j for j,_,_ in topology.release]
    xx=phase.ball_matrix(x)
    zz=phase.ball_matrix(z)
    strength=[[abs(xx[i,j]).upper() for i in te] for j in range(4)]
    zweight=[[abs(zz[i,j]).upper() for i in range(len(rows))] for j in range(4)]
    gamma=[max(abs(xx[i,j]).upper() for i in range(len(rows))) for j in range(4)]
    f=[[sum(c*t for c,t in zip(row,xj,strict=True)).upper() for row in rows] for xj in strength]
    cutoff=tail.amplify(widths,f,max(widths).upper(),duals["residuals"]["observables"],gamma,zweight,k,error)
    for observation,w in zip(result,cutoff["observations"],strict=True):
        if any(w[j]!=observation[j] for j in ("wing_quantity","drive")):
            raise ValueError("Cutoff contrast has a different observation owner")
        observation["cutoff_radius"]=w["cutoff_absolute_upper"]
    print(json.dumps(dict(case=archive["case"],archive_sha256=duals["archive_sha256"],
                          operator_delta_upper=str(error),archive_inverse_upper=str(k),
                          cutoff_inf_norm_upper=str(max(widths).upper()),
                          cutoff_perturbation_upper=cutoff["infinite_perturbation_factor_upper"],
                          earlier_stored_center_relative_upper=archived_check,
                          observations=result),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    qualify(a.repo,a.root)
