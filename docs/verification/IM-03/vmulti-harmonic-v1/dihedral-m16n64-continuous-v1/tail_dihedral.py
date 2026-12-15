"""Bound finite-to-semi-infinite observations on the same 5-degree grid."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bound
import dual_dihedral as dual
import positive_observations as observe


def distance(a,b):
    return phase.dot(phase.sub(a,b),phase.sub(a,b)).sqrt()


def tail_rows(points,segments):
    """Integrate by parts after taking the closed ribbon's endpoint cancellation."""
    length=phase.LENGTH
    frequency=abs(phase.OMEGA/phase.U)
    divisor=4*phase.PI*frequency
    if not frequency>0:
        raise ValueError("Oscillatory cutoff estimate requires nonzero frequency")
    pieces=[(a,b,distance(a,b),min(a[0].lower(),b[0].lower()))
            for _,a,b in segments]
    rows=[]
    for q in points:
        entries=[]
        for a,b,w,first in pieces:
            d=(length+first-q[0]).lower()
            if not d>0:
                raise ValueError("Tail cutoff is not strictly downstream")
            separate=2*(distance(q[1:],a[1:])+distance(q[1:],b[1:]))+12*w
            # Use the mean value theorem across the ribbon for the two
            # longitudinal derivatives; both longitudinal and transverse
            # parts are then proportional to the same physical edge length.
            numerator=min(separate.upper(),(24*w).upper())
            entries.append((numerator/(divisor*d**3)).upper())
        rows.append(entries)
    return rows


def amplify(W,forced,max_w,residuals,primals,duals,k,delta):
    product=(k*delta).upper()
    if not product<1:
        raise ValueError("Finite continuous inverse is unresolved")
    kf=(k/(1-product)).upper()
    closure=(kf*max_w).upper()
    if not closure<1:
        raise ValueError("Semi-infinite inverse is unresolved")
    ki=(kf/(1-closure)).upper()
    result=[]
    for j,r in enumerate(residuals):
        zk=j//4
        gx=j%4
        z_relative=duals[zk]
        p=primals[gx]
        f=forced[gx]
        primal_error=(kf*(bound.upper(r["primal_residual_inf"])+delta*p)).upper()
        dual_error=(kf*(bound.upper(r["dual_residual_l1"])+delta*sum(z_relative))).upper()
        h=[(v+row*primal_error).upper() for v,row in zip(f,W,strict=True)]
        h_max=max(h)
        dual_tail_colsum=(sum(z*row for z,row in zip(z_relative,W,strict=True))+dual_error*max_w).upper()
        radius=(sum(z*source for z,source in zip(z_relative,h,strict=True))+
                dual_error*h_max+dual_tail_colsum*ki*h_max).upper()
        center,finite_radius=bound.observation(r,k,delta)
        magnitude=(abs(center).lower()-finite_radius).lower()
        if not magnitude>0 or not radius<magnitude/2:
            raise ValueError("No useful observation enclosure for semi-infinite wake")
        # Normalize by the semi-infinite amplitude lower bound, because it
        # is the target of the cutoff comparison.
        relative=(radius/(magnitude-radius)).upper()
        phi=(relative.asin()*180/phase.PI).upper()
        result.append(dict(wing_quantity=r["wing_quantity"],drive=r["drive"],
                           cutoff_absolute_upper=str(radius),cutoff_amplitude_percent_upper=str((100*relative).upper()),
                           cutoff_phase_deg_upper=str(phi),finite_primal_diff_upper=str(primal_error),
                           finite_dual_diff_upper=str(dual_error)))
    return dict(continuous_finite_inverse_upper=str(kf),infinite_perturbation_factor_upper=str(closure),
                observations=result)


def main(repo,root):
    start=monotonic()
    archive=bound.read(root/"ideal"/"archive.json")
    _,m,n=archive["case"]
    observe.M,observe.N,observe.SIZE=m,n,2*m*n
    _,points,_,topology,b,l,*_=geometry.geometry(repo,m,n)
    rows=tail_rows(points,topology.release)
    sums=[sum(row).upper() for row in rows]
    width=max(sums).upper()
    formed=monotonic()
    te=[col for col,_,_ in topology.release]
    values={}
    for label in ("ideal","positive"):
        data=bound.read(root/f"dual-{label}.json")
        a=observe.raw(root/label/"q-positive-48.npy", data["archive_sha256"])
        x,z,_=observe.candidates(a,b,l)
        recorded=data["residuals"]
        candidate=sha256(x.astype("<c16",copy=False).tobytes()+z.astype("<c16",copy=False).tobytes()).hexdigest()
        if candidate!=recorded["controlled_candidates_sha256"]:
            raise ValueError("Wake-tail weighting uses a different certified primal or dual")
        xx=phase.ball_matrix(x)
        zz=phase.ball_matrix(z)
        weights=[[abs(xx[i,j]).upper() for i in te] for j in range(4)]
        duals=[[abs(zz[i,j]).upper() for i in range(len(rows))] for j in range(4)]
        max_gamma=[max(abs(xx[i,j]).upper() for i in range(len(rows))) for j in range(4)]
        forced=[[sum(c*t for c,t in zip(row,xj,strict=True)).upper() for row in rows] for xj in weights]
        k=bound.upper(data["inverse"]["original_upper"])
        numerical=dual.operator(root,label,data)
        values[label]=amplify(sums,forced,width,recorded["observables"],max_gamma,duals,k,numerical)
    joint=[]
    core=bound.read(root/"result.json")
    if core["case"]!=archive["case"]:
        raise ValueError("Cutoff and core contrasts use different geometries")
    ideal=bound.read(root/"dual-ideal.json")
    k=bound.upper(ideal["inverse"]["original_upper"])
    numerical=dual.operator(root,"ideal",ideal)
    for contrast,cutoff,record in zip(core["observations"],values["ideal"]["observations"],
                                      ideal["residuals"]["observables"],strict=True):
        if any(contrast[k]!=cutoff[k] or contrast[k]!=record[k] for k in ("wing_quantity","drive")):
            raise ValueError("Cutoff and core contrasts use different observation owners")
        center,radius=bound.observation(record,k,numerical)
        tail=bound.upper(cutoff["cutoff_absolute_upper"])
        change=(bound.upper(contrast["contrast"]["absolute_upper"])+tail).upper()
        target_scale=(abs(center).lower()-radius-tail).lower()
        if not target_scale>0 or not change<target_scale:
            raise ValueError("Unresolved semi-infinite reference for the joint contrast")
        relative=(change/target_scale).upper()
        joint.append(dict(wing_quantity=record["wing_quantity"],drive=record["drive"],
                          absolute_upper=str(change),amplitude_relative_percent_upper=str((100*relative).upper()),
                          phase_deg_upper=str((relative.asin()*180/phase.PI).upper())))
    result=dict(case=archive["case"],length_m=128,fully_bounded_coefficients=len(rows)*len(te),
                case_operator_cutoff_row_l1_upper=str(width),worst_row=sums.index(max(sums)),
                bounds=values,positive128_to_ideal_infinite=joint,entry_bounds_seconds=formed-start,elapsed_seconds=monotonic()-start)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    main(a.repo,a.out)
