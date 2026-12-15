"""Independent continuous positive/ideal 5-degree pilot with 16 observable duals."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import acb,acb_mat,arb
import numpy as np

import certify_phase as phase
import dihedral_wake

M,N=2,8
ANGLE=5
SMALL=None
EPS=arb("1e-5")
SIN=(ANGLE*phase.PI/180).sin()
COS=(ANGLE*phase.PI/180).cos()
SLOPE=SIN/COS


def shifted(point,main):
    return (point[0],point[1],point[2]+SLOPE*abs(point[1])) if main else point


def normal(point,main):
    return (arb(0),SIN*(1 if point[1]<0 else -1),COS) if main else (arb(0),arb(0),arb(1))


def projection(q,n,a,b,radius,analytic=False):
    x,y=phase.sub(q,a),phase.sub(q,b)
    c2=radius**2
    r=acb(phase.dot(x,x)+c2).sqrt(analytic=analytic)
    s=acb(phase.dot(y,y)+c2).sqrt(analytic=analytic)
    cross=(x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
    return phase.dot(cross,n)*(r+s)/(4*phase.PI*r*s*(r*s+phase.dot(x,y)+c2))


def age_column(q,n,a,b,radius):
    far_a,far_b=phase.shift_x(a,phase.LENGTH),phase.shift_x(b,phase.LENGTH)
    end=projection(q,n,far_b,far_a,radius)
    def integrand(t,analytic):
        l,r=phase.shift_x(a,phase.U*t),phase.shift_x(b,phase.U*t)
        chain=sum(projection(q,n,x,y,radius,analytic)
                  for x,y in ((l,r),(r,far_b),(far_a,l)))
        return -phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*t).exp()*(chain+end)
    value=acb.integral(integrand,0,phase.TERMINAL,abs_tol=arb("5e-17"),rel_tol=arb("5e-17"),
                       eval_limit=40_000,depth_limit=40)
    if not value.is_finite():
        raise ValueError("Unresolved independent 5-degree continuous age")
    return value


def mirror(i):
    return i//N*N+N-1-i%N


def case_positive(use_core):
    start=monotonic()
    q,n,closed,release,rhs,load=SMALL
    c=EPS if use_core else arb(0)
    size=len(q)
    a=acb_mat(size,size)
    for i in range(size):
        if i%N>=N//2:
            continue
        coeff=[sum(projection(q[i],n[i],u,v,c) for u,v in phase.edges(face)) for face in closed]
        for j,u,v in release:
            coeff[j]+=age_column(q[i],n[i],u,v,c)
        for j,value in enumerate(coeff):
            a[i,j]=a[mirror(i),mirror(j)]=value
    formed=monotonic()
    actual=load*a.solve(rhs)
    am=phase.centered(a)
    x=phase.ball_matrix(np.linalg.solve(am,phase.centered(rhs)))
    z=phase.ball_matrix(np.linalg.solve(am.T,phase.centered(load).T))
    r=rhs-a*x
    d=load.transpose()-a.transpose()*z
    core_dual=a.transpose().solve(d)
    updated=load*x+z.transpose()*r+core_dual.transpose()*r
    width=arb(0)
    for l,m in zip(actual.entries(),updated.entries(),strict=True):
        if not (l-m).contains(0):
            raise ValueError("Small 5-degree dual correction failed")
        width=max(width,abs(l-m).upper())
    packed=[(str(x.real),str(x.imag)) for x in actual.entries()]
    return packed,dict(core_m=str(c),original_coefficients=size**2,
                       independent_series_integrals=(size//2)*len(release),
                       primal_and_adjoint_corrected_max_width=str(width),
                       assembly_seconds=formed-start,factor_and_dual_seconds=monotonic()-formed)


def main(repo):
    global SMALL
    ref,_=dihedral_wake.load_driver(repo).load_inputs(repo)
    _,qf,nf,bf,_=ref.received_context(ANGLE,M,N)
    physical,closed,release,q=phase.geometry(M,N)
    half=M*N
    normals=[normal(v,i<half) for i,v in enumerate(q)]
    q=[shifted(v,i<half) for i,v in enumerate(q)]
    closed=[tuple(shifted(v,i<half) for v in face) for i,face in enumerate(closed)]
    release=[(j,shifted(a,j<half),shifted(b,j<half)) for j,a,b in release]
    b=phase.inputs(q)
    for i,n in enumerate(normals):
        for j in range(4):
            b[i,j]=n[2]*b[i,j]
    # For Fz/My the ideal and positive kernels differ only in A: flow is
    # streamwise, and the convective and area forces have zero x-component.
    # Thus z in the lever arm cannot affect moment about y.
    l=phase.load_map(physical,M,N)
    if (np.max(np.abs(qf-np.array([[float(v.mid()) for v in p] for p in q])))>1e-12
            or np.max(np.abs(nf-np.array([[float(v.mid()) for v in d] for d in normals])))>1e-12
            or np.max(np.abs(bf-phase.centered(b)))>1e-12):
        raise ValueError("Arb dihedral geometry differs from independent direct geometry")
    SMALL=q,normals,closed,release,b,l
    with ProcessPoolExecutor(max_workers=2,mp_context=mp.get_context("fork")) as pool:
        (ideal_words,ti),(positive_words,tp)=list(pool.map(case_positive,(False,True)))
    def restored(words):
        return acb_mat(l.nrows(),b.ncols(),[acb(arb(r),arb(i)) for r,i in words])
    ideal,positive=restored(ideal_words),restored(positive_words)
    rows=[]
    for i in range(l.nrows()):
        for j in range(b.ncols()):
            difference=abs(positive[i,j]-ideal[i,j])
            ratio=(difference.upper()/abs(ideal[i,j]).lower()).upper()
            rows.append(dict(wing_quantity=i,drive=j,
                             complex_difference_upper=str(difference.upper()),
                             amplitude_relative_percent_upper=str((100*ratio).upper()),
                             phase_deg_upper=str((ratio.asin()*180/phase.PI).upper())))
    print(json.dumps(dict(case=[ANGLE,M,N],positive=tp,ideal=ti,observations=rows),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
