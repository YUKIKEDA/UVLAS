"""A common row-L1 certificate for two nonidentical near receiver/source boxes."""
import json
from hashlib import sha256
from pathlib import Path
import sys
from time import monotonic

from flint import arb

import certify_phase as phase
from geometry_probe import M,N,group_fixed_rule
from group_age_bound import group_data
from individual_root_probe import FRACTIONS,closest_moving_release,closest_longitudinal


BASE=Path('docs/verification/IM-03/vmulti-harmonic-v1')
RADIUS_BUDGET=arb('7.18475e-5')


def checked_artifact(folder,name):
    data=(folder/name).read_bytes()
    refs=json.loads((folder/'manifest.json').read_bytes())['artifacts']
    digest=next(x['sha256'] for x in refs if x['file']==name)
    if sha256(data).hexdigest()!=digest:
        raise ValueError(f'Different stored artifact {name}')
    return json.loads(data)


def common_individual_root_rule(receivers,strips,ages):
    """Take extrema over all pair geometries; integrate no coefficient."""
    fixed=[]
    for a,b in zip(ages[:-1],ages[1:],strict=True):
        c=(a+b)/2
        h=(b-a)/2
        edges=[
            (closest_moving_release(q,l,r,c),closest_longitudinal(q,l,c),closest_longitudinal(q,r,c))
            for q in receivers for l,r in strips
        ]
        root=min(e.root_distance.lower() for pair in edges for e in pair)
        distance=[min(pair[k].distance.lower() for pair in edges) for k in range(3)]
        length=[max(pair[k].length.upper() for pair in edges) for k in range(3)]
        speed=[max(pair[k].length_velocity.upper() for pair in edges) for k in range(3)]
        if any(v<=0 for v in (*distance,root)):
            continue
        candidates=[]
        for eta in FRACTIONS:
            radius=min((eta*root).lower(),(1/phase.OMEGA).lower())
            ratio=(h/radius).upper()
            if not ratio<1:
                continue
            shapes=sum((v+u*radius)/d**2 for v,u,d in zip(length,speed,distance,strict=True))
            bound=(phase.OMEGA*(phase.OMEGA*radius).exp()*(1+eta)/(1-eta)**3*shapes/(4*arb.pi())).upper()
            candidates.append((4*h*bound*ratio**96/(1-ratio)).upper())
        if candidates:
            fixed.append(min(candidates))
    return len(fixed),sum(fixed).upper() if len(fixed)==len(ages)-1 else None


def analyze(label,r_ids,c_ids,points,releases,ages,bridge):
    source_pairs=[(releases[j][1],releases[j][2]) for j in c_ids]
    mapped_columns=[releases[j][0] for j in c_ids]
    receivers=[points[i] for i in r_ids]
    math_box=group_fixed_rule(group_data(receivers,source_pairs),ages,factor_roots=True)
    start=monotonic()
    count,error=common_individual_root_rule(receivers,source_pairs,ages)
    proof_seconds=monotonic()-start
    if error is None:
        raise ValueError('No full age-panel bound for the group')
    if 'global_truncation_only_upper' in math_box:
        error=min(error,arb(math_box['global_truncation_only_upper']).upper())
    recorded=[]
    for i in r_ids:
        recorded.append([bridge[i][j] for j in mapped_columns])
    # Absolute upper includes the exact-rule / Q48 approximation bridge.
    highs=[[arb(e['exact_rule_finite_difference_upper']).upper() for e in r] for r in recorded]
    lows=[[arb(e['exact_rule_finite_difference_lower']).lower() for e in r] for r in recorded]
    by_column=[max(r[j] for r in highs) for j in range(len(c_ids))]
    direct_columns_sum=sum(by_column).upper()
    top=(direct_columns_sum+len(c_ids)*error).upper()
    coarse=(len(c_ids)*(max(by_column)+error)).upper()
    observed_range=max(max(r) for r in lows)
    negative_rounding=observed_range>error
    old_estimate=sum(highs[0]).upper()
    first_row_false_class=any(sum(row).lower()>old_estimate for row in lows[1:])
    if not negative_rounding:
        raise ValueError('Omitting frozen-matrix arithmetic had no actual witness')
    return dict(label=label,original_rows=r_ids,original_source_columns=mapped_columns,group_coefficients=len(r_ids)*len(c_ids),
                box_alone_certified_time_panels=math_box['certified_panels'],
                common_individual_extrema_certified_time_panels=count,
                common_truncation_per_coefficient_upper=str(error),
                frozen_bridge_column_max_l1_upper=str(direct_columns_sum),
                common_whole_row_block_l1_upper=str(top),
                uniform_entry_then_count_l1_upper=str(coarse),
                common_block_budget_fraction_upper=str((top/RADIUS_BUDGET).upper()),
                first_row_finite_l1_upper=str(old_estimate),
                first_row_as_all_rows_disproved=first_row_false_class,
                rounding_bridge_cannot_be_omitted=negative_rounding,
                analytic_remainder_computation_seconds=proof_seconds)


def main(repo):
    started=monotonic()
    bridge=checked_artifact(repo/BASE/'gauss48-roundoff-bridge-v1','block.json')
    mapped={r['row']:{c['column']:c for c in r['coefficients']} for r in bridge['rows']}
    if bridge['coefficient_count']!=1024:
        raise ValueError('Only the 1,024 known coefficients are admissible')
    _,_,releases,points=phase.geometry(M,N)
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    wings,queries,_,_,_=ref.received_context(0,M,N)
    ages=[arb(float(x)) for x in ref.subdivide(ref.age_partition(queries,wings),4)]
    ages[-1]=phase.TERMINAL
    row_ids=lambda start_c,end_c,start_j,end_j: [M*N+i*N+j for i in range(start_c,end_c) for j in range(start_j,end_j)]
    tests=[
        ('adjacent same-wing boxes',row_ids(28,30,32,40),list(range(N+40,N+48))),
        ('overlapping same-wing boxes',row_ids(29,30,36,38),list(range(N+36,N+38))),
    ]
    result=[analyze(label,rows,columns,points,releases,ages,mapped) for label,rows,columns in tests]
    if result[0]['box_alone_certified_time_panels']!=164 or result[1]['box_alone_certified_time_panels']==164:
        raise ValueError('Probe did not exercise the intended distinct geometry regimes')
    if not any(r['first_row_as_all_rows_disproved'] for r in result):
        raise ValueError('Expected measured counterexample to reusing first row')
    print(json.dumps(dict(grid=[0,M,N],result=result,elapsed_seconds=monotonic()-started,
                          scope='Two measured subblocks only. Finite bounds are reused, not generated for other coefficients.'),
                     indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
