"""Exercise M32/N128 5-degree allocation, closure and a bounded row sample."""
import argparse
import json
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import adaptive_dynamic as age
import assemble_positive as assembly
import certify_dihedral as geometry
import certify_phase as phase
import dihedral_small as three
import dihedral_wake
import static_sweep

M,N=32,128
REPS=(0,4000,4096,8114)


class RowSample:
    def __init__(self,ids,values):
        self.rows=dict(zip(ids,values,strict=True))

    def __getitem__(self,ids):
        return np.stack([self.rows[int(i)] for i in ids])


def main(repo):
    first=monotonic()
    assembly.M,assembly.N=M,N
    assembly.SIZE=2*M*N
    assembly.CORE=0.
    assembly.prepare(repo,5)
    ref,wings,q,normals,_,panels,knots,te=assembly.STATE
    if assembly.SIZE!=8192 or len(te)!=256:
        raise ValueError("Joint mixed grid has a different original row or TE owner count")
    ids=[x for i in REPS for x in (i,i//N*N+N-1-i%N)]
    results,_,_=assembly.form(np.array(ids))
    proof_time=monotonic()
    direct=[]
    for order,subdivide in ((24,2),(48,4)):
        local=ref.subdivide(knots,subdivide)
        q0=q[ids]
        n0=normals[ids]
        full=ref.additive_wake(q0,n0,wings,0.,local,order)
        paired=dihedral_wake.reduced_wake(ref)(q0,n0,wings,0.,local,order)
        wrong=dihedral_wake.reduced_wake(ref,reverse_terminal=True)(q0,n0,wings,0.,local,order)
        norm=np.linalg.norm(full,axis=1)
        discrepancy=float(np.max(np.linalg.norm(full-paired,axis=1)/norm))
        flipped=float(np.min(np.linalg.norm(full-wrong,axis=1)/norm))
        if not discrepancy<1e-9 or not flipped>1e-9:
            raise ValueError("Joint mixed row direct closure or terminal orientation failed")
        direct.append(dict(order=order,relative=discrepancy,reversal_min=flipped))
    direct_time=monotonic()
    block,burst,rss=assembly.form(np.arange(2*M*N-64,2*M*N))
    block_time=monotonic()
    if block.shape!=(64,8192):
        raise ValueError("Joint mixed block storage count differs")
    _,q_exact,n_exact,topo,_,_,q64,n64,panels,mirrors=geometry.geometry(repo,M,N)
    geometry.NORMALS={id(q):n for q,n in zip(q_exact,n_exact,strict=True)}
    geometry.CORE=arb(0)
    age.TARGET=arb("3e-9")
    age.math_box_bound=geometry.box_bound
    age.individual_bound=geometry.individual
    age.enclose_finite=geometry.finite
    age.spans_for=geometry.spans
    phase.age_coefficient=geometry.reference
    _,closed,_,_=phase.geometry(M,N)
    control=[tuple(three.shifted(v,i<M*N) for v in f) for i,f in enumerate(closed)]
    geometry.STATE=M,N,q_exact,n_exact,topo,q64,n64,panels,mirrors,ref,RowSample(ids,results),control
    receipts=geometry.worker(REPS)
    complete=monotonic()
    if any(r["near_box_columns"]+r["near_individual_columns"]!=256 for r in receipts):
        raise ValueError("Joint mixed row sample omitted release columns")
    worst=max((arb(s).upper()+arb(d).upper()).upper() for row in receipts for s,d in zip(
        row["static"],row["dynamic_plus_addition_l1_upper"],strict=True))
    print(json.dumps(dict(case=[5,M,N],unknowns=8192,release_columns=256,archive_npy_bytes=8192**2*16+128,
                          dense64_block_bytes=block.nbytes,legacy_gauss_direct_controls=direct,
                          certified_rows=ids,certified_representatives=REPS,
                          sample_original_full_rows=len(ids),sample_operator_delta_upper=str(worst),
                          sample_static_coefficients=len(ids)*8192,sample_release_coefficients=len(ids)*256,
                          sample_analytic_age_nodes=sum(r["moving_edge_node_calls"] for r in receipts),
                          direct_and_closure_seconds=direct_time-proof_time,compact_assembly_seconds=proof_time-first,
                          one_full_64_block_seconds=burst,one_64_block_worker_peak_rss_kib=rss,
                          eight_full_row_bound_seconds=complete-block_time,
                          parent_aggregate_rss_kib=static_sweep.sample_process_rss()),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
