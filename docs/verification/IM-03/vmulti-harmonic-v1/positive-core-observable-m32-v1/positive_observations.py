"""Shared solves, certified original residuals, and selected weighted core forcing."""
import argparse
from hashlib import file_digest,sha256
import json
from pathlib import Path
from time import monotonic

from flint import acb,arb
import numpy as np
from scipy.linalg import lu_factor,lu_solve

import certify_phase as phase
import dual_phase
import verified_inverse_bound as proof

M,N=32,128
SIZE=2*M*N
ARCHIVED_IDEAL="5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be"
LABELS=("main_Fz","main_My","tail_Fz","tail_My")
DRIVES=("main-heave","main-pitch","tail-heave","tail-pitch")


def read(p):
    return json.loads(p.read_bytes())


def raw(path,sha):
    with path.open("rb") as f:
        if file_digest(f,"sha256").hexdigest()!=sha:
            raise ValueError("Numerical operator archive hash changed")
    A=np.load(path,allow_pickle=False,mmap_mode="r")
    if A.shape!=(SIZE,SIZE) or A.dtype!=np.complex128:
        raise ValueError("Numerical operator has changed shape")
    return A


def ez(x):
    return acb(arb(float(x.real)),arb(float(x.imag)))


def rz(z):
    return dict(real=str(z.real),imag=str(z.imag))


def bounds(values):
    return max(abs(value).upper() for value in values)


def l1(values):
    return sum(abs(value).upper() for value in values).upper()


def candidates(A,b,l):
    start=monotonic()
    left=np.array([i for i in range(SIZE) if i%N<N//2])
    right=left//N*N+N-1-left%N
    projected,_,_=proof.split_q48(A,left,right,1)
    f=lu_factor(projected,overwrite_a=True,check_finite=False)
    factored=monotonic()
    bx=phase.centered(b)
    lz=phase.centered(l)
    core_x=lu_solve(f,(bx[left]+bx[right])/2,check_finite=False)
    core_z=lu_solve(f,lz[:,left].T+lz[:,right].T,trans=1,check_finite=False)/2
    x=np.empty((SIZE,4),dtype=np.complex128)
    z=np.empty_like(x)
    x[left]=x[right]=core_x
    z[left]=z[right]=core_z
    solved=monotonic()
    return x,z,dict(parity_and_factor_seconds=factored-start,multi_rhs_and_dual_seconds=solved-factored)


def qualify(A,b,l,x,z):
    start=monotonic()
    r=[]
    d=[]
    for drive in range(4):
        r.append([b[i,drive]-v for i,v in enumerate(dual_phase.bounded_product(A,x[:,drive]))])
    for obs in range(4):
        d.append([l[obs,i]-v for i,v in enumerate(dual_phase.bounded_product(A,z[:,obs],transpose=True))])
    certified=monotonic()
    xx=phase.ball_matrix(x)
    zz=phase.ball_matrix(z)
    xnorm=[bounds(xx[i,j] for i in range(SIZE)) for j in range(4)]
    znorm=[l1(zz[i,j] for i in range(SIZE)) for j in range(4)]
    nr=[bounds(a) for a in r]
    nd=[l1(a) for a in d]
    nominal=l*xx
    output=[]
    for obs in range(4):
        for drive in range(4):
            correction=sum(zz[i,obs]*val for i,val in enumerate(r[drive]))
            center=nominal[obs,drive]+correction
            output.append(dict(wing_quantity=LABELS[obs],drive=DRIVES[drive],
                               nominal=rz(nominal[obs,drive]),corrected_frozen=rz(center),
                               exact_correction=rz(correction),
                               primal_residual_inf=str(nr[drive]),dual_residual_l1=str(nd[obs]),
                               gamma_inf=str(xnorm[drive]),dual_l1=str(znorm[obs])))
    report=dict(controlled_candidates_sha256=sha256(x.astype("<c16",copy=False).tobytes()+
                                                   z.astype("<c16",copy=False).tobytes()).hexdigest(),
                observables=output,original_residuals_seconds=certified-start,
                weighted_centers_seconds=monotonic()-certified)
    return report,r,zz


def main(repo,q0,root):
    start=monotonic()
    owner=read(root/"full-assembly.json")
    q_pos=raw(root/"positive/q-positive-48.npy",owner["raw_sha256"])
    q_ideal=raw(q0,ARCHIVED_IDEAL)
    physical,_,_,points=phase.geometry(M,N)
    B=phase.inputs(points)
    L=phase.load_map(physical,M,N)
    xp,zp,tp=candidates(q_pos,B,L)
    x0,z0,t0=candidates(q_ideal,B,L)
    ideal,r_ideal,_=qualify(q_ideal,B,L,x0,z0)
    positive,_,positive_z=qualify(q_pos,B,L,xp,zp)
    # Apply the finite positive operator to the same ideal-side candidate,
    # then contract the change with the positive-side tail-My dual.
    force_core=[]
    mixed=[]
    for i,val in enumerate(dual_phase.bounded_product(q_pos,x0[:,1])):
        r=B[i,1]-val
        mixed.append(r)
        force_core.append(r-r_ideal[1][i])
    weighted=sum(positive_z[i,3]*v for i,v in enumerate(force_core))
    unsigned=sum(abs(positive_z[i,3]*v).upper() for i,v in enumerate(force_core)).upper()
    sample=abs(ez(q_pos[8064,8064])-ez(q_ideal[8064,8064])).lower()
    q0_inv=arb(read(repo/"docs/verification/IM-03/vmulti-harmonic-v1/stored-inverse-defect-v1/full.json")
               ["exact_original_Q48_inverse_norm_inf_upper"]).upper()
    if not q0_inv*sample>1:
        raise ValueError("Expected failure of the ideal inverse uniform perturbation condition")
    out=dict(positive_sha256=owner["raw_sha256"],ideal_sha256=ARCHIVED_IDEAL,
             dimension=SIZE,positive=positive,ideal=ideal,positive_solve=tp,ideal_solve=t0,
             target_cross_forcing=dict(weighted=rz(weighted),unsigned_entry_sum=str(unsigned),
                                       core_forcing_inf=str(bounds(force_core)),
                                       mixed_positive_primal_inf=str(bounds(mixed))),
             core_finite_single_coefficient_lower=str(sample),
             ideal_uniform_neumann_rejected=True,total_seconds=monotonic()-start)
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("ideal",type=Path)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    main(a.repo,a.ideal,a.root)
