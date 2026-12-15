"""Positive-core chord-series pilot on the frozen two-wing physical geometry."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import math
import multiprocessing as mp
from pathlib import Path
from time import monotonic

import numpy as np

import dihedral_wake

CORE=1e-5
CONFIG=None
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
FAMILIES=("cosine","leading_square")
GRID=((4,16),(8,16),(16,16),(8,32))


def altered_wing(ref,m,n,dihedral,*,tail):
    chord_nodes=(np.arange(m+1,dtype=np.float64)/m)**2
    span_nodes=(1-np.cos(np.linspace(0.0,math.pi,n//2+1)))/2
    span=np.r_[span_nodes-1,span_nodes[1:]]
    ring=np.r_[0.75*chord_nodes[:-1]+0.25*chord_nodes[1:],1]
    query=0.25*chord_nodes[:-1]+0.75*chord_nodes[1:]

    def coordinates(fractions,eta):
        x,t=np.broadcast_arrays(fractions[:,None],eta[None,:])
        r=np.abs(t)
        if tail:
            return np.stack((5+2.5*r*math.tan(math.radians(20))+x*(1-0.6*r),
                             2.5*t,np.full_like(x,0.6)),axis=-1)
        return np.stack((4*r*math.tan(math.radians(35))+x*(1.5-0.9*r),
                         4*t,4*r*math.tan(math.radians(dihedral))),axis=-1)
    vertices=coordinates(ring,span)
    points=coordinates(query,(span[:-1]+span[1:])/2).reshape(-1,3)
    normal=np.cross(ref.FLOW,np.diff(vertices[:-1],axis=1)).reshape(-1,3)
    normal/=np.linalg.norm(normal,axis=1)[:,None]
    return vertices,points,normal


def word(z):
    return np.stack((z.real,z.imag),axis=-1).tolist()


def assemble(ref,vertices,points,normals,panels,boundaries,orders):
    balanced=dihedral_wake.reduced_wake(ref)
    source_strips=vertices[0].shape[1]-1
    nrows=len(points)
    work=[np.empty((nrows,nrows),dtype=np.complex128) for _ in orders]
    for i in range(0,nrows,64):
        rows=slice(i,i+64)
        static=ref.ring_projection(points[rows],normals[rows],panels,CORE)
        for a,(order,pieces) in zip(work,orders,strict=True):
            update=balanced(points[rows],normals[rows],vertices,CORE,
                            ref.subdivide(boundaries,pieces),order)
            a[rows]=static
            a[rows,nrows//2-source_strips:nrows//2]+=update[:,:source_strips]
            a[rows,nrows-source_strips:nrows]+=update[:,source_strips:]
    return work


def reference_fixture(ref,case,vertices,points,normals,rhs,panels,bounds):
    refine=ref.subdivide(bounds,4)
    base=ref.ring_projection(points,normals,panels,CORE)
    result,residual=ref.evaluate(base,vertices,points,normals,rhs,CORE,refine,48)
    ideal_base=ref.ring_projection(points,normals,panels,0)
    ideal,_=ref.evaluate(ideal_base,vertices,points,normals,rhs,0,refine,48)
    rec=dict(case=list(case),vertices_m=[v.tolist() for v in vertices],
             collocation_m=points.tolist(),normals=normals.tolist(),
             panel_starts_seconds=refine[:-1].tolist(),
             diagnostic_direct_positive_residual=residual,
             shifted_ideal_loads=word(ideal["dual"][:,[2,4],:]))
    rec.update({k:word(v) for k,v in result.items()})
    return rec


def run_case(entry):
    family,d,m,n=entry
    repo,out=CONFIG
    grid=dihedral_wake.load_driver(repo)
    ref,_=grid.load_inputs(repo)
    if family=="leading_square":
        ref.wing=lambda m,n,a,*,tail:altered_wing(ref,m,n,a,tail=tail)
    vertices,points,normal,rhs,panels=ref.received_context(d,m,n)
    boundaries=ref.age_partition(points,vertices)
    nrows=len(points)
    selected=[0,n-1,nrows//2-1,nrows//2,nrows-n-1,nrows-1]
    direct=[]
    paired=dihedral_wake.reduced_wake(ref)
    for order,pieces in grid.RULES:
        p=ref.subdivide(boundaries,pieces)
        reference=ref.additive_wake(points[selected],normal[selected],vertices,CORE,p,order)
        fast=paired(points[selected],normal[selected],vertices,CORE,p,order)
        delta=float(np.max(np.linalg.norm(fast-reference,axis=1)/np.linalg.norm(reference,axis=1)))
        if not delta<1e-9:
            raise ValueError("Direct closed wake sample differs")
        direct.append(delta)

    started=monotonic()
    matrices=assemble(ref,vertices,points,normal,panels,boundaries,grid.RULES)
    loads=[]
    residual=[]
    for a in matrices:
        gamma=np.linalg.solve(a,rhs)
        loads.append(grid.observations(ref,vertices,gamma))
        residual.append(float(np.max(grid.residual(a,gamma,rhs))))
    rel=float(np.max(np.abs(loads[1]-loads[0])/np.abs(loads[1])))
    if max(residual)>=1e-11 or not rel<1e-9:
        raise ValueError("Positive-core original rows or quadrature diagnosis did not pass")
    result=dict(family=family,case=[d,m,n],core_radius_m=CORE,direct_row_max_relative=max(direct),
                original_l2_by_rule_max=residual,two_rule_load_difference_max=rel,loads=word(loads[1]),
                seconds=monotonic()-started)
    if family=="leading_square" and (m,n)==(4,16):
        fixture=reference_fixture(ref,(d,m,n),vertices,points,normal,rhs,panels,boundaries)
        result["direct_fixture_loads_max_relative"]=float(np.max(
            np.abs(loads[1]-(np.array(fixture["dual"])[:,[2,4],:,0]
                            +1j*np.array(fixture["dual"])[:,[2,4],:,1]))/np.abs(loads[1])))
        path=out/f"product-d{d}-m4-n16.json"
        identity=dict(schema="uvlas.vmulti-harmonic-positive-core-companion/1",
                      core_radius_m=CORE,wake_length_m=ref.LENGTH,omega_rad_s=ref.OMEGA,
                      velocity_m_s=ref.FLOW.tolist(),density_kg_m3=ref.DENSITY,
                      moment_origin_m=ref.ORIGIN.tolist(),motions=ref.MOTIONS,records=[fixture])
        path.write_text(json.dumps(identity,separators=(",",":"),allow_nan=False)+"\n")
        result["product_fixture"]=dict(name=path.name,sha256=sha256(path.read_bytes()).hexdigest())
    print(f"positive layout {family} {d} {m} {n} done",flush=True,file=__import__("sys").stderr)
    return result


def main(repo,out,workers):
    global CONFIG
    out.mkdir(parents=True,exist_ok=True)
    if (out/"results.json").exists():
        raise FileExistsError(out/"results.json")
    CONFIG=repo,out
    tasks=[(family,d,m,n) for family in FAMILIES for d in (0,5) for m,n in GRID]
    with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context("fork")) as pool:
        results=list(pool.map(run_case,tasks))
    out.joinpath("results.pending.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    out.joinpath("results.pending.json").replace(out/"results.json")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,choices=(1,2,4),default=4)
    a=p.parse_args()
    main(a.repo,a.out,a.workers)
