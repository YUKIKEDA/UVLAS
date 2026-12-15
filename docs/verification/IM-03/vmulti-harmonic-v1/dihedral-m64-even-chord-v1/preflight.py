"""Check independent original rows on both reflection sides before M64."""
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
import verified_inverse_bound as proof

M,N=64,128
REPS=(0,1951,8076,8192,12191,16261)


class Rows:
    def __init__(self,values,rep,mirror):
        self.data=dict(zip(rep,values,strict=True))
        self.mirror=mirror

    def __getitem__(self,ids):
        return np.stack([self.data[int(i)] if int(i) in self.data
                         else self.data[int(self.mirror[i])][self.mirror]
                         for i in ids])


def main(repo):
    start=monotonic()
    proof.binary64_environment()
    m,n=M,N
    size=2*m*n
    assembly.M,assembly.N,assembly.SIZE,assembly.CORE=m,n,size,0.
    assembly.prepare(repo,5)
    ref,wings,q,normal,_,panels,ages,te=assembly.STATE
    mirror=np.array([i//n*n+n-1-i%n for i in range(size)])
    reps=np.array(REPS)
    if np.any(reps%n>=n//2):
        raise ValueError("Only first-half span positions were planned")
    rows=np.r_[reps,mirror[reps]]
    saved,_,_=assembly.form(reps)
    view=Rows(saved,reps,mirror)
    for i in reps:
        mate=mirror[i]
        if not np.array_equal(view[[i]][0],view[[mate]][0,mirror]):
            raise ValueError("Original mirrored row is not a permutation of the retained row")
    picked=view[rows]
    check=[]
    for order,slices in ((24,2),(48,4)):
        part=ref.subdivide(ages,slices)
        straight=ref.additive_wake(q[rows],normal[rows],wings,0.,part,order)
        coupled=dihedral_wake.reduced_wake(ref)(q[rows],normal[rows],wings,0.,part,order)
        wrong=dihedral_wake.reduced_wake(ref,reverse_terminal=True)(q[rows],normal[rows],wings,0.,part,order)
        physical=ref.ring_projection(q[rows],normal[rows],panels,0.).astype(np.complex128)
        physical[:,te]+=straight
        scale=np.linalg.norm(physical,axis=1)
        independent=np.linalg.norm(physical-picked,axis=1)/scale
        defect=float(np.max(np.linalg.norm(straight-coupled,axis=1)/scale))
        rejected=float(np.min(np.linalg.norm(straight-wrong,axis=1)/scale))
        if not (np.max(independent)<1e-9 and defect<1e-9 and rejected>1e-10):
            raise ValueError("Mirrored rows missed direct closure or terminal sign mutation")
        check.append(dict(order=order,retained_max_relative=float(np.max(independent[:len(reps)])),
                          reconstructed_max_relative=float(np.max(independent[len(reps):])),
                          independent_rows_relative=defect,terminal_sign_gap_lower=rejected))
    direct_end=monotonic()
    block,secs,rss=assembly.form(np.arange(size-n,size-n+n//2))
    q_ref,q_exact,n_exact,topo,_,_,q64,n64,panels,mirror=geometry.geometry(repo,m,n)
    wanted=tuple(int(i) for i in reps)
    geometry.NORMALS={id(q):v for q,v in zip(q_exact,n_exact,strict=True)}
    geometry.CORE=arb(0)
    age.TARGET=arb("3e-8")
    age.math_box_bound=geometry.box_bound
    age.individual_bound=geometry.individual
    age.enclose_finite=geometry.finite
    age.spans_for=geometry.spans
    phase.age_coefficient=geometry.reference
    _,frozen,_,_=phase.geometry(m,n)
    control=[tuple(three.shifted(v,i<m*n) for v in f) for i,f in enumerate(frozen)]
    geometry.STATE=m,n,q_exact,n_exact,topo,q64,n64,panels,mirror,q_ref,view,control
    interval_start=monotonic()
    results=geometry.worker(wanted)
    peak=max((arb(s).upper()+arb(d).upper()).upper() for r in results for s,d in zip(
        r["static"],r["dynamic_plus_addition_l1_upper"],strict=True))
    certified=set(r["row"] for r in results)|set(r["mirror"] for r in results)
    if certified!=set(rows) or any(r["near_box_columns"]+r["near_individual_columns"]!=len(te) for r in results):
        raise ValueError("Sample proof lost an original receiver or release column")
    print(json.dumps(dict(case=[5,m,n],unknowns=size,te_columns=len(te),original_control_members=rows.tolist(),
                          checked_static=len(rows)*size,checked_release=len(rows)*len(te),
                          matched_original_and_mirrored=check,interval_per_column_target="3e-8",
                          sampled_full_row_l1_upper=str(peak),interval_12_original_seconds=monotonic()-interval_start,
                          one_64_rep_block_bytes=block.nbytes,one_64_rep_block_seconds=secs,
                          one_64_rep_block_worker_rss_kib=rss,independent_closure_seconds=direct_end-start,
                          representative_archive_bytes=size*size//2*16+128,
                          binary64_environment_checked=True,
                          full_process_sample_rss_kib=static_sweep.sample_process_rss()),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
