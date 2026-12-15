"""Certify selected complete rows of the horizontal original continuous operator."""
import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np
from flint import acb, arb
from scipy.linalg import lu_factor, lu_solve

import certify_phase as phase
from closed_edge_reuse import Counters,Topology,coefficients,shared_row,direct_row,check_overlap


M,N=32,128
MATRIX_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'


def exact(value):
    return acb(arb(float(value.real)),arb(float(value.imag)))


def magnitude_upper(value):
    return abs(value).upper()


def directed_upper(value):
    return str(value.upper())


def powers(x,z):
    return sha256(x.astype('<c16',copy=False).tobytes()+z.astype('<c16',copy=False).tobytes()).hexdigest()


def source_matrix(path):
    with path.open('rb') as stream:
        if file_digest(stream,'sha256').hexdigest()!=MATRIX_SHA:
            raise ValueError('Wrong original Q48 matrix bytes')
    matrix=np.load(path,mmap_mode='r',allow_pickle=False)
    dim=2*M*N
    if matrix.dtype!=np.complex128 or matrix.shape!=(dim,dim):
        raise ValueError('Wrong original Gauss48 matrix')
    return matrix


def select(x,z):
    if any(v.shape!=(2*M*N,) or not np.isfinite(v).all() for v in (x,z)):
        raise ValueError('Wrong selected-direction vectors')
    left=np.arange(2*M*N).reshape(-1,N)[:,:N//2].ravel()
    mirrored=left//N*N+N-1-left%N
    if any(not np.array_equal(v[left],v[mirrored]) for v in (x,z)):
        raise ValueError('The retained candidate must have exact binary mirror copies')
    return pick_rows(left,z)


def pick_rows(left,z):
    rows=[]
    for offset in (0,M*N):
        candidates=left[(offset<=left)&(left<offset+M*N)]
        rows.append(int(candidates[np.argmax(np.abs(z[candidates]))]))
    return rows


def construct(matrix,physical,points):
    rhs=phase.inputs(points)
    load=phase.load_map(physical,M,N)
    b=phase.centered(rhs).reshape(-1,4)[:,1]
    l=phase.centered(load)[3,:]
    dim=len(points)
    inds=np.arange(dim).reshape(-1,N)
    left=inds[:,:N//2].ravel()
    right=inds[:,N//2:][:,::-1].ravel()
    even=np.empty((left.size,left.size),dtype=np.complex128,order='F')
    start=monotonic()
    for i in range(0,left.size,64):
        s=slice(i,min(i+64,left.size))
        a,d=left[s],right[s]
        even[s,:]=(matrix[np.ix_(a,left)]+matrix[np.ix_(a,right)]
                   +matrix[np.ix_(d,left)]+matrix[np.ix_(d,right)])/2
    fact=lu_factor(even,overwrite_a=True)
    g=lu_solve(fact,(b[left]+b[right])/2)
    u=lu_solve(fact,l[left]+l[right],trans=1)/2
    x,z=np.empty(dim,dtype=np.complex128),np.empty(dim,dtype=np.complex128)
    x[left]=x[right]=g
    z[left]=z[right]=u
    return x,z,monotonic()-start


def audit_selection(topology,x,z):
    selected=select(x,z)
    one=sum(abs(exact(v)) for v in z).lower()
    if not one>0:
        raise ValueError('Expected a nonzero dual candidate')
    included=[val for i in selected for val in (z[i],z[topology.mirror(i)])]
    mass=(sum(magnitude_upper(exact(v)) for v in included)/one).upper()
    zero=np.zeros_like(z)
    orig=pick_rows(np.arange(2*M*N).reshape(-1,N)[:,:N//2].ravel(),zero)
    if selected==orig:
        raise ValueError('Selection negative control failed')
    return dict(vector_bytes_sha256=powers(x,z),original_rows=len(x),
                selected_representative_rows=selected,
                selected_original_rows=[number for i in selected for number in (i,topology.mirror(i))],
                selected_dual_l1_mass_fraction_upper=directed_upper(mass),
                dual_zero_selects_different_rows=True)


def sparse_wake_sample(topology, q):
    selected=[]
    for wing in (0,1):
        spans=topology.release[wing*N:(wing+1)*N]
        middle=min(range(N),key=lambda j:float(abs((spans[j][1][1]+spans[j][2][1])/2-q[1])))
        first=max(0,min(N-16,middle-8))
        selected.extend(s[0] for s in spans[first:first+16])
    return selected


def preflight(topology,points,rows):
    report=[]
    for i in rows:
        q=points[i]
        fast=[]
        start=monotonic()
        for a,b in topology.edges[::32]:
            fast.append(phase.project(q,a,b))
        static_seconds=monotonic()-start
        start=monotonic()
        subset=sparse_wake_sample(topology,q)
        counts=Counters()
        closed,ages,_=shared_row(topology,q,counts,subset)
        wake_seconds=monotonic()-start
        if any(not value.is_finite() for value in (*fast,*closed.values(),*ages.values())):
            raise ValueError('Nonfinite preflight')
        projected=(static_seconds*len(topology.edges)/len(fast)+wake_seconds*(4*N+2)/counts.integrals)
        report.append(dict(row=i,static_sample_edges=len(fast),wake_sample_strips=len(subset),
                           wake_sample_counts=vars(counts),static_sample_seconds=static_seconds,
                           wake_sample_seconds=wake_seconds,
                           linear_forecast_seconds=projected,
                           allowed=False if 2*projected>60 else True))
    return report


def delta_row(continuous,q48,x,z,rhs):
    delta=[f-exact(s) for f,s in zip(continuous,q48,strict=True)]
    abs_coeff=[magnitude_upper(v) for v in delta]
    weighted=[d*xx for d,xx in zip(delta,x,strict=True)]
    total=sum(weighted)
    archive_act=sum(exact(a)*v for a,v in zip(q48,x,strict=True))
    continuous_act=sum(a*v for a,v in zip(continuous,x,strict=True))
    overlap=check_overlap(continuous_act-archive_act,total)
    row_norm=sum(abs_coeff).upper()
    dual_norm=(magnitude_upper(z)*row_norm).upper()
    static_only=[v for j,v in enumerate(abs_coeff) if j//N%M!=M-1]
    trailing=[v for j,v in enumerate(abs_coeff) if j//N%M==M-1]
    return (dict(max_entry_gap_upper=directed_upper(max(abs_coeff)),
                 static_only_max_entry_gap_upper=directed_upper(max(static_only)),
                 trailing_max_entry_gap_upper=directed_upper(max(trailing)),
                 delta_row_l1_upper=directed_upper(row_norm),
                 dual_partial_row_l1_upper=directed_upper(dual_norm),
                 projected_delta_complex=str(total),
                 projected_delta_upper=directed_upper(magnitude_upper(total)),
                 projected_without_cancellation_upper=directed_upper(sum(magnitude_upper(v) for v in weighted)),
                 archive_original_primal_residual_upper=directed_upper(magnitude_upper(rhs-archive_act)),
                 continuous_original_primal_residual=str(rhs-continuous_act),
                 continuous_original_primal_residual_upper=directed_upper(magnitude_upper(rhs-continuous_act)),
                 independent_action_identity_gap_upper=directed_upper(overlap),
                 dual_weighted_delta_upper=directed_upper(magnitude_upper(z*total))),
            total,dual_norm)


def crossing_check(closed,segments,q,pairs):
    for j,value in pairs:
        subset=tuple(item for item in segments if item[0]==j)
        independent=direct_row(q,[closed[j]],[(0,a,b) for _,a,b in subset],Counters())[0]
        check_overlap(independent,value)


def full_rows(matrix,geometry,topology,selection,x,z):
    _,closed,segments,points=geometry
    rhs=phase.inputs(points)
    x_balls=[exact(v) for v in x]
    original_rows=[]
    partial=[]
    partial_dual=[]
    ownership=[]
    all_counts=[]
    for r in selection:
        start=monotonic()
        counts=Counters()
        ring,age,_=shared_row(topology,points[r],counts)
        row=coefficients(topology,ring,age,range(len(points)))
        # Reconstruct the unshifted and the last trailing panel of each wing independently.
        picked=(0,M*N-1,M*N,2*M*N-1)
        crossing_check(closed,segments,points[r],[(j,row[j]) for j in picked])
        stop=monotonic()
        own_error=magnitude_upper(row[r]-exact(matrix[r,r]))
        swapped_error=abs(row[r]-exact(matrix[topology.mirror(r),r])).lower()
        if not swapped_error>own_error:
            raise ValueError('Wrong original mirror-row pairing went undetected')
        ownership.append(dict(row=r,matching_diagonal_difference_upper=directed_upper(own_error),
                              swapped_row_diagonal_difference_lower=str(swapped_error)))
        all_counts.append(dict(row=r,kernel_counts=vars(counts),
                               shared_assembly_and_four_direct_controls_seconds=stop-start))
        for i in (r,topology.mirror(r)):
            actual=([row[j] for j in range(len(points))] if i==r
                    else [row[topology.mirror(j)] for j in range(len(points))])
            audit,projection,d_norm=delta_row(actual,matrix[i],x_balls,exact(z[i]),rhs[i,1])
            original_rows.append(dict(row=i,archive_row_sha256=sha256(matrix[i].astype('<c16',copy=False).tobytes()).hexdigest(),
                                      weight_binary64_hex=[float(z[i].real).hex(),float(z[i].imag).hex()],**audit))
            partial.append(exact(z[i])*projection)
            partial_dual.append(d_norm)
    return dict(grid=[0,M,N],rows=original_rows,assembly=all_counts,
                partial_selected_sum_complex=str(sum(partial)),
                partial_selected_sum_abs_upper=directed_upper(magnitude_upper(sum(partial))),
                partial_selected_triangle_bound_upper=directed_upper(sum(magnitude_upper(v) for v in partial)),
                partial_selected_dual_perturbation_l1_upper=directed_upper(sum(partial_dual)),
                ownership_negative_control=ownership,
                coverage='Four original rows only; all original source columns in each selected row. '
                         'The other 8188 rows, full dual defect and inverse sensitivity are unverified.',
                peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('select','preflight','rows'))
    parser.add_argument('matrix',type=Path)
    parser.add_argument('vectors',type=Path)
    parser.add_argument('--approval',type=Path)
    args=parser.parse_args()
    matrix=source_matrix(args.matrix)
    geometry=phase.geometry(M,N)
    physical,closed,segments,points=geometry
    topology=Topology(M,N,closed,segments)
    if args.mode=='select':
        x,z,seconds=construct(matrix,physical,points)
        result=audit_selection(topology,x,z)
        np.savez(args.vectors,x=x,z=z)
        result['seconds']=seconds
    else:
        with np.load(args.vectors,allow_pickle=False) as archive:
            x,z=archive['x'],archive['z']
        selection=audit_selection(topology,x,z)
        if args.mode=='preflight':
            result=dict(selection=selection,preflight=preflight(topology,points,selection['selected_representative_rows']))
        else:
            approved=json.loads(args.approval.read_bytes())
            if approved['selection']!=selection or not all(row['allowed'] for row in approved['preflight']):
                raise ValueError('Preflight did not approve this direction and effort')
            result=full_rows(matrix,geometry,topology,selection['selected_representative_rows'],x,z)
            result['selection']=selection
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
