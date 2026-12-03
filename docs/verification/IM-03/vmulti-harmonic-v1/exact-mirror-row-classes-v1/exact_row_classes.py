"""Count exact flow-preserving local geometries and archived mirror defects."""
from collections import Counter
from hashlib import file_digest,sha256
import json
from pathlib import Path
import sys
from time import monotonic

from flint import arb
import numpy as np

import certify_phase as phase
from verified_inverse_bound import binary64_environment,half_difference_abs,positive_row_upper


M,N,H=32,128,64
Q48_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'


def monomial(power):
    degree=power%128
    return {degree:1} if degree<64 else {degree-64:-1}


def terms(*items):
    coefficients={}
    for poly,factor in items:
        for k,c in poly.items():
            coefficients[k]=coefficients.get(k,0)+factor*c
    return {k:v for k,v in coefficients.items() if v}


def multiply(a,b):
    product={}
    for j,x in a.items():
        for k,y in b.items():
            t=monomial(j+k)
            for degree,sign in t.items():
                product[degree]=product.get(degree,0)+x*y*sign
    return {k:v for k,v in product.items() if v}


def scaled_coordinate(index,stride):
    power=index*stride
    # 4*((1-cos(k*pi/64))/2) = 2-z**k-z**(-k).
    return terms(({0:2},1),(monomial(power),-1),(monomial(-power),-1))


def signature_key(wing,chord,span):
    a,b=scaled_coordinate(span,1),scaled_coordinate(span+1,1)
    s8=terms((a,1),(b,1))
    y_span_twice,root_times_ten,taper_times_ten=(8,15,9) if wing==0 else (5,10,6)
    # 16 times half-span-width in meters.
    width=terms((b,y_span_twice),(a,-y_span_twice))
    low,high=scaled_coordinate(chord,2),scaled_coordinate(chord+1,2)
    alpha16=terms((low,1),(high,3))
    leftover=terms(({0:16},1),(alpha16,-1))
    width80=terms(({0:8*root_times_ten},1),(s8,-taper_times_ten))
    # 1280 times upstream streamwise distance to the TE at the receiver's y.
    gap=multiply(leftover,width80)
    return tuple(sorted(width.items())),tuple(sorted(gap.items()))


def eval_real(poly,scale):
    return sum(c*(phase.PI*k/64).cos() for k,c in poly)/scale


def physical_mirror(points,segments):
    for i,q in enumerate(points):
        j=(i//N)*N+N-1-i%N
        mate=points[j]
        if not all(a.overlaps(b) for a,b in zip(q,(mate[0],-mate[1],mate[2]),strict=True)):
            raise ValueError('Receiver mirror control failed')
    for i,(_,a,b) in enumerate(segments):
        j=(i//N)*N+N-1-i%N
        _,mate_l,mate_r=segments[j]
        flip=lambda p:(p[0],-p[1],p[2])
        if any(not u.overlaps(v) for src,dst in ((a,flip(mate_r)),(b,flip(mate_l)))
               for u,v in zip(src,dst,strict=True)):
            raise ValueError('Release edge involution did not reverse the endpoints')


def local_classes(points,segments):
    physical_mirror(points,segments)
    out=[]
    controls=[]
    for wing in (0,1):
        widths=Counter()
        seen=Counter()
        for i in range(M):
            for j in range(H):
                width,gap=signature_key(wing,i,j)
                widths[width]+=1
                seen[width,gap]+=1
                if (i,j) in ((0,0),(M-1,H-1),(M//2,H//2)):
                    k=(wing*M+i)*N+H+j
                    _,a,b=segments[wing*N+H+j]
                    q=points[k]
                    physical_gap=(a[0]+b[0])/2-q[0]
                    physical_width=(b[1]-a[1])/2
                    if not (eval_real(width,16).overlaps(physical_width)
                            and eval_real(gap,1280).overlaps(physical_gap)):
                        raise ValueError('Cyclotomic signature did not reproduce exact model')
                    controls.append(k)
        start,end=(signature_key(wing,M-1,x) for x in (0,H-1))
        if not start[0]==end[0] or start[1]==end[1]:
            raise ValueError('Width-only false equality control failed')
        diff=eval_real(start[1],1280)-eval_real(end[1],1280)
        if not diff>0:
            raise ValueError('Expected a distinct streamwise proximity within same-width pair')
        out.append(dict(wing=wing,positive_span_rows=M*H,own_strip_exact_local_classes=len(seen),
                        exact_half_width_only_classes=len(widths),largest_local_class=max(seen.values()),
                        width_only_false_merge_example=[(wing*M+M-1)*N+H,(wing*M+M-1)*N+N-1],
                        example_streamwise_clearance_difference_lower=str(diff.lower()),
                        tip_last_chord_minimum_upstream_gap=str(eval_real(end[1],1280))))
    # With centered unchanged U and normal, the available y reflection is the only
    # nontrivial rigid isometry. Distinct wings have analytically distinct TE slopes.
    main_s=(phase.PI*35/180).tan()-arb(9)/40
    tail_s=(phase.PI*20/180).tan()-arb(6)/25
    if not main_s>tail_s:
        raise ValueError('Surface slopes did not separate')
    return dict(by_wing=out,exact_own_strip_classes=sum(x['own_strip_exact_local_classes'] for x in out),
                separate_wing_slopes_lower_difference=str((main_s-tail_s).lower()),
                direct_Geometry_Arb_cross_checks=controls,
                receiver_reflections_checked=len(points),release_reflections_checked=len(segments),
                width_only_false_merge_rejected=True)


def mirror_matrix(path):
    binary64_environment()
    with path.open('rb') as stream:
        if file_digest(stream,'sha256').hexdigest()!=Q48_SHA:
            raise ValueError('Wrong archived Q48 matrix')
    a=np.load(path,mmap_mode='r',allow_pickle=False)
    size=2*M*N
    if a.dtype!=np.complex128 or a.shape!=(size,size):
        raise ValueError('Wrong actual Q48 shape')
    rows=np.arange(size).reshape(-1,N)[:,H:].ravel()
    all_indices=np.arange(size)
    mirrored_columns=(all_indices//N)*N+N-1-all_indices%N
    mirrors=mirrored_columns[rows]
    difference=arb(0)
    nonidentical=0
    symmetric=0
    for i in range(0,len(rows),64):
        block=slice(i,min(i+64,len(rows)))
        left=a[rows[block],:]
        right=a[np.ix_(mirrors[block],mirrored_columns)]
        abs_half=half_difference_abs(left,right)
        difference=max(difference,2*positive_row_upper(abs_half))
        identical=np.all(left.view(np.uint64).reshape(left.shape+(2,))==
                         right.view(np.uint64).reshape(right.shape+(2,)),axis=-1)
        nonidentical+=int(np.count_nonzero(~identical))
        symmetric+=int(np.sum(np.all(identical,axis=1)))
    wrong=abs(a[rows[0],rows[0]]-a[mirrors[0],rows[0]])
    if not wrong>1:
        raise ValueError('Incorrect mirror column was not distinguished')
    return dict(archived_matrix_sha256=Q48_SHA,raw_bit_identical_row_pairs=symmetric,
                differing_coefficient_pairs=nonidentical,coefficient_pairs_tested=len(rows)*size,
                archive_mirror_discrepancy_row_l1_upper=str(difference.upper()),
                wrong_mirror_columns_rejected=True)


def sampled_orbits(repo,mirror_result):
    read=repo/'docs/verification/IM-03/vmulti-harmonic-v1/near-far-original-rows-v1'
    manifest=json.loads((read/'manifest.json').read_bytes())
    proof=(read/'eight.json').read_bytes()
    pin=next(v['sha256'] for v in manifest['artifacts'] if v['file']=='eight.json')
    data=json.loads(proof)
    if sha256(proof).hexdigest()!=pin or data['matrix_sha256']!=Q48_SHA:
        raise ValueError('The eight prior original rows changed')
    archived_mirror=arb(mirror_result['archive_mirror_discrepancy_row_l1_upper']).upper()
    orbits=[]
    times=[]
    for row in data['rows']:
        i=row['row']
        j=(i//N)*N+N-1-i%N
        old=arb(row['full_row_l1_upper']).upper()
        transferred=(old+archived_mirror).upper()
        orbits.append(dict(original_row=i,mirrored_row=j,sampled_original_error_upper=str(old),
                           mirrored_error_upper_with_archive_difference=str(transferred)))
        times.append(row['total_row_seconds'])
    unique={min(r['original_row'],r['mirrored_row']) for r in orbits}
    if len(unique)!=8:
        raise ValueError('Expected eight distinct sampled orbits')
    remaining=2*M*H-len(unique)
    return dict(known_orbits=orbits,known_original_and_mirror_rows=2*len(unique),
                maximum_within_known_rows_and_mirrors_upper=str(max(arb(r['mirrored_error_upper_with_archive_difference']).upper()
                                                                  for r in orbits)),
                remaining_representative_rows=remaining,
                remaining_original_rows=2*remaining,
                extrapolation_of_sample_times_only_hours=[remaining*min(times)/3600,remaining*max(times)/3600],
                mean_sample_time_extrapolation_hours=remaining*sum(times)/len(times)/3600,
                cost_scope='Sample-time scaling only. No bound or larger residual computation.')


def main(matrix,repo):
    start=monotonic()
    _,_,release,points=phase.geometry(M,N)
    local=local_classes(points,release)
    after_classes=monotonic()
    frozen=mirror_matrix(matrix)
    print(json.dumps(dict(grid=[0,M,N],original_rows=len(points),verified_flow_preserving_rigid_reflection_classes=len(points)//2,
                          exact_near_own_strip_geometry=local,raw_archive_symmetry=frozen,
                          sampled_orbit_reuse=sampled_orbits(repo,frozen),
                          classification_seconds=after_classes-start,
                          finite_archive_scan_seconds=monotonic()-after_classes),indent=2))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
