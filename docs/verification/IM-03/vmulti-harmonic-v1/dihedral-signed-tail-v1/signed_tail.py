"""Stream the signed leading tail term and a twice-integrated remainder."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import acb, arb
import numpy as np

import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bound
import positive_observations as observe
import static_sweep
import tail_dihedral as broad

STATE=None
L=phase.LENGTH
K=phase.OMEGA/phase.U
UNIT=4*phase.PI
PHASOR=(-phase.J*K*L).exp()/(phase.J*K)
EPS=arb(0)


def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])


def one_term(q,n,a,b,length):
    edge=phase.sub(b,a)
    x=phase.sub(q,phase.shift_x(a,length))
    y=phase.sub(q,phase.shift_x(b,length))
    r=(phase.dot(x,x)+EPS**2).sqrt()
    t=(phase.dot(y,y)+EPS**2).sqrt()
    dr,dt=-x[0]/r,-y[0]/t
    p=r*t
    dp=dr*t+r*dt
    s=p+phase.dot(x,y)+EPS**2
    ds=dp-x[0]-y[0]
    c=phase.dot(cross(edge,x),n)
    dc=n[2]*edge[1]-n[1]*edge[2]
    span=(dc*(r+t)+c*(dr+dt)-c*(r+t)*(dp/p+ds/s))/(p*s)
    longitudinal=(n[2]*y[1]-n[1]*y[2])/t**3-(n[2]*x[1]-n[1]*x[2])/r**3
    return (longitudinal-span)/UNIT


def remainder(q,a,b,length,width):
    d=(length+min(a[0].lower(),b[0].lower())-q[0]).lower()
    if not d>0 or not K>0:
        raise ValueError("Tail length or harmonic frequency does not separate")
    return (150*width/(UNIT*K**2*d**4)).upper()


def factor(value):
    return (-phase.J*K*value).exp()/(phase.J*K)


def row_receipt(i):
    points,normals,edges,g,weights=STATE
    q,n=points[i],normals[i]
    action=[acb(0) for _ in range(4)]
    residual=[arb(0) for _ in range(4)]
    total=arb(0)
    sum_remaining=arb(0)
    for col,(a,b,length) in enumerate(edges):
        h=one_term(q,n,a,b,L)
        remain=remainder(q,a,b,L,length)
        total+=(abs(h)/K+remain).upper()
        sum_remaining+=remain
        for j in range(4):
            action[j]+=h*g[j][col]
            residual[j]+=remain*weights[j][col]
    return i,[observe.rz(PHASOR*s) for s in action],[str(e.upper()) for e in residual],str(total.upper()),str(sum_remaining.upper())


def exact_response(k,delta):
    if not k*delta<1:
        raise ValueError("Finite continuous inverse is unresolved")
    return (k/(1-k*delta)).upper()


def apply(signed,radii,row_bounds,records,k,delta,gamma,dual):
    kf=exact_response(k,delta)
    total=max(row_bounds)
    if not kf*total<1:
        raise ValueError("Cannot enclose the continuous semi-infinite inverse")
    ki=(kf/(1-kf*total)).upper()
    values=[]
    for index,row in enumerate(records):
        obs,drive=divmod(index,4)
        z=dual[obs]
        sz=[abs(y).upper() for y in z]
        ep=(kf*(bound.upper(row["primal_residual_inf"])+delta*gamma[drive])).upper()
        ed=(kf*(bound.upper(row["dual_residual_l1"])+delta*sum(sz))).upper()
        stop=[(r+w*ep).upper() for r,w in zip(radii[drive],row_bounds,strict=True)]
        mat=[(abs(at).upper()+missing).upper()
             for at,missing in zip(signed[drive],stop,strict=True)]
        max_mat=max(mat)
        dual_u=(sum(a*b for a,b in zip(sz,row_bounds,strict=True))+ed*total).upper()
        leading=-sum(a*b for a,b in zip(z,signed[drive],strict=True))
        first=(sum(a*b for a,b in zip(sz,stop,strict=True))+ed*max_mat).upper()
        second=(dual_u*ki*max_mat).upper()
        radius=(first+second).upper()
        c,finite=bound.observation(row,k,delta)
        enhanced=c+leading
        full=(finite+radius).upper()
        if not abs(enhanced).lower()>full:
            raise ValueError("Corrected semi-infinite observation contains zero")
        values.append(dict(wing_quantity=row["wing_quantity"],drive=row["drive"],
                           center=observe.rz(enhanced),radius=str(full),finite_center=observe.rz(c),
                           finite_radius=str(finite),signed_cutoff_center=observe.rz(leading),
                           cutoff_remaining_radius=str(radius),cutoff_linear_remainder=str(first),
                           cutoff_inverse_remainder=str(second)))
    return ki,total,values


def main(repo,root,expected,processes):
    global STATE
    start=monotonic()
    card=bound.read(root/"ideal"/"archive.json")
    source=bound.read(root/"dual-ideal.json")
    if card["case"]!=list(expected) or source["case"]!=card["case"] or source["core_m"]!=0:
        raise ValueError("Signed endpoint proof has a different 5-degree grid")
    if card["raw_sha256"]!=source["archive_sha256"]:
        raise ValueError("Signed endpoint proof has a different ideal archive")
    _,m,n=expected
    observe.M,observe.N,observe.SIZE=m,n,2*m*n
    _,q,norm,topo,b,l,*_=geometry.geometry(repo,m,n)
    proof=root/"proof-ideal"
    data=bound.read(proof/"summary.json")
    raw_proof=(proof/"numeric.json").read_bytes()
    if (not data["full"] or data["case"]!=card["case"] or data["core_m"]!=0
            or data["archive_sha256"]!=source["archive_sha256"]
            or data["original_rows"]!=2*m*n or data["release_coefficients"]!=4*m*n*n
            or sha256(raw_proof).hexdigest()!=data["data_sha256"]):
        raise ValueError("Full continuous finite operator does not own the same archive")
    k=bound.upper(source["inverse"]["original_upper"])
    delta=bound.upper(data["operator_delta_upper"])
    matrix=observe.raw(root/"ideal"/"q-positive-48.npy",source["archive_sha256"])
    x,z,_=observe.candidates(matrix,b,l)
    identity=sha256(x.astype("<c16",copy=False).tobytes()+z.astype("<c16",copy=False).tobytes()).hexdigest()
    if identity!=source["residuals"]["controlled_candidates_sha256"]:
        raise ValueError("Known tolerances belong to different primal or dual words")
    xx=phase.ball_matrix(x)
    zz=phase.ball_matrix(z)
    vertices=[col for col,_,_ in topo.release]
    edges=[(a,b,broad.distance(a,b).upper()) for _,a,b in topo.release]
    gt=[[xx[i,j] for i in vertices] for j in range(4)]
    gw=[[abs(y).upper() for y in v] for v in gt]
    zt=[[zz[i,j] for i in range(len(q))] for j in range(4)]
    gamma=[max(abs(xx[i,j]).upper() for i in range(len(q))) for j in range(4)]
    STATE=q,norm,edges,gt,gw
    del matrix,xx,zz,x,z
    founded=monotonic()
    receipt=[]
    rss=static_sweep.sample_process_rss()
    with ProcessPoolExecutor(max_workers=processes,mp_context=mp.get_context("fork")) as pool:
        for i,v in enumerate(pool.map(row_receipt,range(len(q)),chunksize=16)):
            if v[0]!=i:
                raise ValueError("Lost an original 5-degree endpoint row")
            receipt.append(v)
            if i%128==0:
                rss=max(rss,static_sweep.sample_process_rss())
                if rss>4*1024**2 or monotonic()-founded>900:
                    raise ValueError("Endpoint proof resource limit")
    combined=monotonic()
    w0=[[bound.complex_ball(v[1][j]) for v in receipt] for j in range(4)]
    er=[[bound.upper(v[2][j]) for v in receipt] for j in range(4)]
    tw=[bound.upper(v[3]) for v in receipt]
    ki,w,values=apply(w0,er,tw,source["residuals"]["observables"],k,delta,gamma,zt)
    print(json.dumps(dict(case=list(expected),operator_sha256=source["archive_sha256"],
                          finite_proof_sha256=data["data_sha256"],signed_rows=len(receipt),
                          cutoff_coefficients=len(receipt)*len(vertices),
                          twice_integrated_row_l1_upper=str(max(bound.upper(v[4]) for v in receipt)),
                          signed_operator_norm_upper=str(w),infinite_inverse_norm_upper=str(ki),
                          observations=values,endpoint_seconds=combined-founded,
                          elapsed_seconds=monotonic()-start,peak_aggregate_rss_kib=rss),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    p.add_argument("n",type=int,choices=(64,128))
    p.add_argument("--workers",type=int,choices=(1,4),default=4)
    a=p.parse_args()
    main(a.repo,a.root,(5,16,a.n),a.workers)
