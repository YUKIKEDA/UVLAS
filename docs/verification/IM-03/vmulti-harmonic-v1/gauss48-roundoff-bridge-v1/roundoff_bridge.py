"""Certified finite-Gauss48 bridge to archived Binary64 coefficients, one same-wing block."""
import argparse
from hashlib import file_digest,sha256
import json
from pathlib import Path
import resource
import sys
from time import monotonic

import numpy as np
from flint import acb,arb

import certify_phase as phase


M,N=32,128
BASE=Path('docs/verification/IM-03/vmulti-harmonic-v1')
Q48_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'
SELECTED_COLUMNS=[(2*M-1)*N+j for j in range(32,48)]
PILOT_RECEIVERS=(7712,7845,7980,8111)
ALL_RECEIVERS=tuple(M*N+i*N+j for i in range(28,32) for j in range(32,48))
DIRECT_CONTROL_ROW=7845
FOUR_PI=4*arb.pi()


def exact(value):
    return acb(arb(float(value.real)),arb(float(value.imag)))


def upper(value):
    return str(value.upper())


def read_matrix(filename):
    with filename.open('rb') as source:
        if file_digest(source,'sha256').hexdigest()!=Q48_SHA:
            raise ValueError('Wrong original Q48 matrix bytes')
    matrix=np.load(filename,allow_pickle=False,mmap_mode='r')
    if matrix.dtype!=np.complex128 or matrix.shape!=(8192,8192):
        raise ValueError('Wrong original Q48 dimensions')
    return matrix


def prior(repo):
    roots=repo/BASE/'individual-age-roots-pilot-v1'
    boxes=repo/BASE/'grouped-age-remainder-pilot-v1'
    four=repo/BASE/'observable-continuous-rows-v1'
    records=[]
    for folder,filename in ((roots,'detailed.json'),(boxes,'n128-refinement.json'),(four,'rows.json')):
        manifest=json.loads((folder/'manifest.json').read_bytes())
        expected=next(v['sha256'] for v in manifest['artifacts'] if v['file']==filename)
        raw=(folder/filename).read_bytes()
        if sha256(raw).hexdigest()!=expected:
            raise ValueError('Changed proof record')
        records.append(json.loads(raw))
    individual,grouped,earlier_rows=records
    same_wing=next(r for r in grouped['result'] if r['receiver']==[1,28,32] and r['source']==[1,32])
    qualified=same_wing['refinement'][-1]['factored_roots']
    root_coefficients=[(c['original_row'],c['original_column']) for c in individual['coefficient_records']]
    checks=[
        len(set(root_coefficients))==individual['fixed_rule_completed_coefficients']==80,
        qualified['coefficients_with_every_time_panel_bound']==944,
        all(r in ALL_RECEIVERS and c in SELECTED_COLUMNS for r,c in root_coefficients),
        individual['old_time_panels_per_coefficient']==grouped['fixed_math_Gauss48_panels']==164,
    ]
    if not all(checks):
        raise ValueError('Incomplete same-wing coefficient coverage')
    shared=arb(qualified['worst_complete_remainder_upper']).upper()
    unshared=max(arb(c['fixed_mathematical_Gauss48_remainder_upper']).upper() for c in individual['coefficient_records'])
    previous=next(r for r in earlier_rows['rows'] if r['row']==DIRECT_CONTROL_ROW)
    return max(shared,unshared),previous


def finite_rule(repo):
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    wings,queries,_,_,_=ref.received_context(0,M,N)
    ages=[arb(float(a)) for a in ref.subdivide(ref.age_partition(queries,wings),4)]
    ages[-1]=phase.TERMINAL
    if len(ages)!=165 or not all(a<b for a,b in zip(ages[:-1],ages[1:],strict=True)):
        raise ValueError('Different real quadrature boundaries')
    rule=[arb.legendre_p_root(48,k,weight=True) for k in range(48)]
    if not (sum(w for _,w in rule).contains(2) and all(-1<x<1 and w>0 for x,w in rule)):
        raise ValueError('Unresolved exact Gauss48 weights')
    values=[]
    for a,b in zip(ages[:-1],ages[1:],strict=True):
        center,half=(a+b)/2,(b-a)/2
        for x,w in rule:
            age=center+half*x
            weight=half*w*(-phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*age).exp())
            values.append((phase.U*age,weight.real,weight.imag))
    return values


def release_integral(q,left,right,nodes):
    dx0=q[0]-left[0]
    dx1=q[0]-right[0]
    dy0=q[1]-left[1]
    dy1=q[1]-right[1]
    dy0sq,dy1sq=dy0*dy0,dy1*dy1
    xy=dy0*dy1
    shift_cross=dy0-dy1
    constant_cross=dx0*dy1-dx1*dy0
    real,imag=arb(0),arb(0)
    for shift,u,v in nodes:
        x0,x1=dx0-shift,dx1-shift
        r0=(x0*x0+dy0sq).sqrt()
        r1=(x1*x1+dy1sq).sqrt()
        distance_product=r0*r1
        denominator=distance_product*(distance_product+x0*x1+xy)
        value=(constant_cross+shift*shift_cross)*(r0+r1)/denominator
        real+=value*u
        imag+=value*v
    return acb(real,imag)/FOUR_PI


def longitudinal_integral(q,node,nodes):
    dx=q[0]-node[0]
    tail=dx-phase.LENGTH
    dy=q[1]-node[1]
    normy=dy*dy
    r1=(tail*tail+normy).sqrt()
    real,imag=arb(0),arb(0)
    for shift,u,v in nodes:
        head=dx-shift
        r0=(head*head+normy).sqrt()
        distance_product=r0*r1
        denominator=distance_product*(distance_product+head*tail+normy)
        value=(phase.LENGTH-shift)*dy*(r0+r1)/denominator
        real+=value*u
        imag+=value*v
    return acb(real,imag)/FOUR_PI


def validate_moving_kernels(points,strips,nodes):
    # Compare optimized real formulas with the original independent closed-segment evaluator.
    for i,j,ka in ((ALL_RECEIVERS[0],0,0),(DIRECT_CONTROL_ROW,5,77),(ALL_RECEIVERS[-1],15,6200)):
        q=points[i]
        a,b=strips[j]
        for shift,_,_ in nodes[ka:ka+2]:
            left,right=phase.shift_x(a,shift),phase.shift_x(b,shift)
            references=[phase.project(q,left,right),phase.project(q,left,phase.shift_x(a,phase.LENGTH))]
            radius_weights=[(shift,arb(1),arb(0))]
            optimized=[release_integral(q,a,b,radius_weights),longitudinal_integral(q,a,radius_weights)]
            if any(not (p-q).contains(0) for p,q in zip(optimized,references,strict=True)):
                raise ValueError('Optimized finite-node kernel differs from independent segment')


def evaluate_row(matrix,i,points,closed,strips,nodes,truncation,previous):
    q=points[i]
    begin=monotonic()
    endpoint_nodes=[pair[0] for pair in strips]+[strips[-1][1]]
    long=[longitudinal_integral(q,v,nodes) for v in endpoint_nodes]
    terminal_weight=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    row=[]
    for j,(a,b) in enumerate(strips):
        column=SELECTED_COLUMNS[j]
        static=sum(phase.project(q,v,w) for v,w in phase.edges(closed[column]))
        closing=phase.project(q,phase.shift_x(b,phase.LENGTH),phase.shift_x(a,phase.LENGTH))
        wake=release_integral(q,a,b,nodes)+long[j+1]-long[j]+terminal_weight*closing
        value=static+wake
        if not value.is_finite():
            raise ValueError('Nonfinite Gauss48 coefficient enclosure')
        stored=exact(matrix[i,column])
        difference=abs(value-stored)
        direct=None
        if i==DIRECT_CONTROL_ROW:
            reference=static+phase.age_coefficient(q,a,b)
            if not abs(reference-value).lower()<=truncation:
                raise ValueError('Continuous independent integral did not overlap with finite-rule proof')
            direct=str(abs(reference-stored).upper())
        row.append(dict(column=column,exact_rule_finite_difference_lower=str(difference.lower()),
                        exact_rule_finite_difference_upper=upper(difference),
                        total_coefficient_difference_upper=upper(difference+truncation),
                        independent_closed_age_difference_upper=direct))
    l1=sum(arb(r['total_coefficient_difference_upper']).upper() for r in row).upper()
    proof=dict(row=i,coefficients=row,
               l1_difference_upper=upper(l1),
               elapsed_seconds=monotonic()-begin)
    if i==DIRECT_CONTROL_ROW:
        source_hash=sha256(matrix[i].astype('<c16',copy=False).tobytes()).hexdigest()
        if source_hash!=previous['archive_row_sha256']:
            raise ValueError('The known raw Q48 original row changed')
        expected=arb(previous['delta_row_l1_upper']).upper()
        if not l1<=expected:
            raise ValueError('The new selected columns exceeded the prior entire-row signed-geometry bound')
        proof['comparison_to_prior_closed_continuous_row']=dict(
            archived_row_sha256=source_hash,proved_direct_coefficients=len(row),
            prior_whole_row_l1_upper=str(expected),
            candidate_subset_l1_upper=str(l1))
    return proof


def summarize(results,nodes,truncation,setup):
    coefficients=[(r['row'],c) for r in results for c in r['coefficients']]
    upper_coeff=lambda entry:arb(entry[1]['total_coefficient_difference_upper']).upper()
    lower_coeff=lambda entry:arb(entry[1]['exact_rule_finite_difference_lower']).lower()
    top=max(coefficients,key=upper_coeff)
    omitted=max(coefficients,key=lower_coeff)
    positive=sum(lower_coeff(item)>truncation for item in coefficients)
    if positive==0:
        raise ValueError('Negative control did not distinguish a truncation-only claim')
    timing=sum(r['elapsed_seconds'] for r in results)
    return dict(grid=[0,M,N],original_matrix_sha256=Q48_SHA,shared_rule_setup_seconds=setup,
                evaluated_rows=len(results),coefficient_count=len(coefficients),
                quadrature_nodes_per_edge=len(nodes),
                shared_moving_edge_node_evaluations=len(nodes)*33*len(results),
                mathematical_truncation_radius_upper=str(truncation),
                max_coefficient_difference_upper=upper(upper_coeff(top)),
                max_coefficient_coordinates=[top[0],top[1]['column']],
                max_selected_row_l1_difference_upper=upper(max(arb(r['l1_difference_upper']).upper() for r in results)),
                omitting_rounding_bridge_rejected_coefficients=positive,
                counterexample_largest_finite_difference_lower=str(lower_coeff(omitted)),
                elapsed_seconds_after_setup=timing,
                peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                rows=results)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    parser.add_argument('matrix',type=Path)
    parser.add_argument('run',type=Path)
    parser.add_argument('mode',choices=('pilot','block'))
    args=parser.parse_args()
    start=monotonic()
    matrix=read_matrix(args.matrix)
    truncation,previous=prior(args.repo)
    _,closed,segments,points=phase.geometry(M,N)
    strips=[(a,b) for _,a,b in segments[N+32:N+48]]
    nodes=finite_rule(args.repo)
    validate_moving_kernels(points,strips,nodes)
    setup=monotonic()-start
    args.run.mkdir(exist_ok=True)
    receipts=[]
    rows=PILOT_RECEIVERS if args.mode=='pilot' else ALL_RECEIVERS
    for i in rows:
        outfile=args.run/f'row-{i}.json'
        if outfile.exists():
            proof=json.loads(outfile.read_bytes())
        else:
            proof=evaluate_row(matrix,i,points,closed,strips,nodes,truncation,previous)
            temp=outfile.with_suffix('.pending.json')
            temp.write_text(json.dumps(proof,indent=2)+'\n')
            temp.replace(outfile)
            print(f"Verified row {i} in {proof['elapsed_seconds']:.2f}s",file=sys.stderr,flush=True)
        if proof['row']!=i or [r['column'] for r in proof['coefficients']]!=SELECTED_COLUMNS:
            raise ValueError('Incomplete reusable row')
        receipts.append(proof)
    print(json.dumps(summarize(receipts,nodes,truncation,setup),indent=2,allow_nan=False))


if __name__=='__main__':
    main()
