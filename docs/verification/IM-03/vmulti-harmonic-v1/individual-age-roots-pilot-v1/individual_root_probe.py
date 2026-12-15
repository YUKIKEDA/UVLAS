"""Analyze the smallest real/complex denominator roots of 80 N128 near coefficients."""
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic

from flint import arb
import numpy as np
import certify_phase as phase

from geometry_probe import M,N,combine,group_fixed_rule
from refine_failed_groups import block_rows,strip_data


ZERO=arb(0)
TARGETS=('1e-8','1e-10','1e-12')
FRACTIONS=(arb(1)/2,arb(2)/3,arb(3)/4,arb(7)/8)


def exact_maximum(values):
    return max(v.upper() for v in values)


def exact_minimum(values):
    return min(v.lower() for v in values)


@dataclass
class Geometry:
    distance: arb
    root_distance: arb
    length: arb
    length_velocity: arb


def closest_moving_release(q,left,right,t):
    """Release translates at U, so the closest complex root follows distance to the segment."""
    a,b=phase.shift_x(left,phase.U*t),phase.shift_x(right,phase.U*t)
    edge=phase.sub(b,a)
    r=phase.sub(q,a)
    length_square=phase.dot(edge,edge)
    projection=phase.dot(edge,r)
    if not length_square>0:
        raise ValueError('Degenerate release edge')
    if projection.upper()<=0:
        sq=phase.dot(r,r)
    elif projection.lower()>=length_square.upper():
        other=phase.sub(q,b)
        sq=phase.dot(other,other)
    else:
        # The infinite extension is a safe distance lower bound if the nearest point
        # of the finite segment might be an endpoint. Use a noncancelling cross norm.
        cross=(r[1]*edge[2]-r[2]*edge[1],r[2]*edge[0]-r[0]*edge[2],r[0]*edge[1]-r[1]*edge[0])
        sq=phase.dot(cross,cross)/length_square
    distance=sq.sqrt()
    return Geometry(distance,distance/phase.U,length_square.sqrt(),ZERO)


def closest_longitudinal(q,node,t):
    """Minimize the distance of roots over the moving-to-fixed segment's affine speed."""
    x_end=q[0]-node[0]-phase.LENGTH
    perpendicular=phase.sub(q[1:],node[1:])
    perpendicular_sq=phase.dot(perpendicular,perpendicular)
    transverse=perpendicular_sq.sqrt()
    length=phase.LENGTH-phase.U*t
    x_head=x_end+length
    gap=max(ZERO,(-x_head).lower(),x_end.lower())
    minimum_distance=(gap**2+perpendicular_sq).sqrt()
    q2=x_end*x_end+perpendicular_sq
    if not (length>0 and q2>0 and transverse>0):
        raise ValueError(f'Unresolved longitudinal real-pole exclusion at {t}: {length}, {q2}, {transverse}, {q}, {node}')
    # With inverse moving fraction v >= 1, minimize (x_end*v+length)**2 + transverse**2*v**2.
    vertex=-x_end*length/q2
    if vertex.upper()<=1:
        root_distance=(x_head*x_head+perpendicular_sq).sqrt()/phase.U
    else:
        # Taking the unconstrained minimum also safely covers ambiguous endpoint choices.
        root_distance=length*transverse/(phase.U*q2.sqrt())
    return Geometry(minimum_distance,root_distance,length,phase.U)


def real_release_pole(q,left,right):
    """All selected receivers and strips share the exact same tail-wing height."""
    if not right[1]>left[1]:
        raise ValueError('Invalid physical release orientation')
    if q[1]<left[1] or q[1]>right[1]:
        return None
    if not left[1]<q[1]<right[1]:
        raise ValueError('Could not place the real pole in the strip parameter')
    s=(q[1]-left[1])/(right[1]-left[1])
    age=(q[0]-left[0]-(right[0]-left[0])*s)/phase.U
    if not age.upper()<0:
        raise ValueError('The release encounters a real pole in or too near the integration domain')
    return age


def panel_enclosure(q,left,right,a,b):
    center=(a+b)/2
    half=(b-a)/2
    objects=[
        closest_moving_release(q,left,right,center),
        closest_longitudinal(q,left,center),
        closest_longitudinal(q,right,center),
    ]
    edge_roots=[edge.root_distance.lower() for edge in objects]
    poles=min(edge_roots)
    if not poles>0:
        raise ValueError('No strict nearest-root distance')
    inverse_omega=(1/phase.OMEGA).lower()
    bounds=[]
    for eta in FRACTIONS:
        radius=min((eta*poles).lower(),inverse_omega)
        ratio=(half/radius).upper()
        if not ratio<1:
            continue
        shape=arb(0)
        for edge in objects:
            gap=edge.distance.lower()
            if not gap>0:
                raise ValueError('Unresolved real segment distance')
            shape+=(edge.length+edge.length_velocity*radius)/gap**2
        growth=phase.OMEGA*(phase.OMEGA*radius).exp()
        amplitude=(growth*(1+eta)/(1-eta)**3*shape/(4*arb.pi())).upper()
        remainder=(4*half*amplitude*ratio**96/(1-ratio)).upper()
        bounds.append((remainder,ratio,radius))
    return poles,min(bounds,key=lambda item:item[0]) if bounds else None,edge_roots


def failed_coefficients(ages,points,release):
    targets=[]
    group_coordinates=[]
    for chord in range(28,32):
        for span in range(32,48,2):
            receiver=block_rows(points,1,chord,span,1,2)
            for s in range(32,48,2):
                given=strip_data(release,1,s,2)
                old=group_fixed_rule(combine(receiver,given),ages,factor_roots=True)
                if 'global_truncation_only_upper' not in old:
                    group_coordinates.append([chord,span,s,old['certified_panels']])
                    targets.extend((M*N+chord*N+j,N+k)
                                   for j in (span,span+1) for k in (s,s+1))
    if len(targets)!=80 or len(set(targets))!=80:
        raise ValueError('The previously unresolved set did not reproduce')
    return targets,group_coordinates


def coefficient_tests(q,left,right,ages):
    caps=[]
    approximate=[]
    bounds_by_edge=[]
    for a,b in zip(ages[:-1],ages[1:],strict=True):
        roots,enclosed,edges=panel_enclosure(q,left,right,a,b)
        caps.append(roots)
        approximate.append(enclosed)
        bounds_by_edge.append(edges)
    existing=[e for e in approximate if e is not None]
    fixed_upper=sum(e[0] for e in existing).upper() if len(existing)==len(approximate) else None
    pole=real_release_pole(q,left,right)
    omitted=0
    if pole is not None:
        for a,b,c,edges in zip(ages[:-1],ages[1:],caps,bounds_by_edge,strict=True):
            separation=abs((a+b)/2-pole).upper()
            if not c<=separation:
                raise ValueError('An observed real pole was excluded by the nearest-root lower estimate')
            if min(edges[1:])>separation:
                omitted+=1
    attempts=[]
    for target in TARGETS:
        epsilon=arb(target)
        new_count=0
        new_bound=arb(0)
        changed=0
        max_level=0
        for a,b,base in zip(ages[:-1],ages[1:],approximate,strict=True):
            todo=[(a,b,0,base)]
            touched=False
            while todo:
                start,end,level,value=todo.pop()
                budget=(epsilon*(end-start)/phase.TERMINAL).lower()
                if value is not None and value[0]<=budget:
                    new_count+=1
                    new_bound+=value[0]
                    max_level=max(max_level,level)
                else:
                    midpoint=(start+end)/2
                    if level>=16:
                        raise ValueError('Diagnostic subdivision limit reached')
                    todo.extend(((start,midpoint,level+1,panel_enclosure(q,left,right,start,midpoint)[1]),
                                 (midpoint,end,level+1,panel_enclosure(q,left,right,midpoint,end)[1])))
                    touched=True
            changed+=int(touched)
        if not new_bound.upper()<=epsilon.lower():
            raise ValueError('Subdivided total exceeded the coefficient diagnostic width')
        attempts.append(dict(target_coefficient_remainder=target,panels_after_refinement=new_count,
                             old_panels_split=changed,max_level=max_level,
                             whole_remainder_upper=str(new_bound.upper())))
    return dict(real_release_pole=str(pole) if pole is not None else None,
                min_old_panel_root_distance_lower=str(exact_minimum(caps)),
                release_and_two_longitudinal_minimum_root_lower=[
                    str(min(v[k] for v in bounds_by_edge)) for k in (0,1,2)],
                real_pole_would_be_missed_using_only_longitudinal_distances_panels=omitted,
                old_panel_count=len(approximate),certified_old_panel_count=len(existing),
                nearest_root_old_max_ratio_upper=str(exact_maximum([v[1] for v in existing])),
                fixed_mathematical_Gauss48_remainder_upper=str(fixed_upper) if fixed_upper is not None else None,
                refinements=attempts)


def analytic_controls():
    left=(arb(0),arb(0),arb(0))
    right=(arb(0),arb(2),arb(0))
    receiver=(arb(-1),arb(1),arb(0))
    at=arb(0)
    pole=real_release_pole(receiver,left,right)
    release=closest_moving_release(receiver,left,right,at)
    if not (pole is not None and pole.contains(-1/phase.U) and release.root_distance.contains(1/phase.U)):
        raise ValueError('Known real release root failed')
    q=(arb(118),arb(1),arb(0))
    t=(phase.LENGTH-20)/phase.U
    root=closest_longitudinal(q,left,t).root_distance
    exact=1/arb(101).sqrt()
    if not (root.overlaps(exact) and abs(root-exact).upper()<arb('1e-24')):
        raise ValueError('Analytic interior minimizer did not reproduce')
    return dict(real_release_root=str(pole),closest_longitudinal_root_distance=str(root),
                both_cases_verified=True)


def main(repo):
    start=monotonic()
    _,_,release,points=phase.geometry(M,N)
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    wings,queries,_,_,_=ref.received_context(0,M,N)
    ages=[arb(float(v)) for v in ref.subdivide(ref.age_partition(queries,wings),4)]
    ages[-1]=phase.TERMINAL
    targets,groups=failed_coefficients(ages,points,release)
    selection_seconds=monotonic()-start
    roots_start=monotonic()
    records=[]
    for qi,si in targets:
        column,left,right=release[si]
        result=coefficient_tests(points[qi],left,right,ages)
        records.append(dict(original_row=qi,original_column=column,**result))
    roots_seconds=monotonic()-roots_start
    missed=sum(r['real_pole_would_be_missed_using_only_longitudinal_distances_panels'] for r in records)
    if missed<=0:
        raise ValueError('Nearest-real-pole negative control had no actual witness')
    report=dict(grid=[0,M,N],source_tail_boxes=groups,
                selection_seconds=selection_seconds,individual_bounds_seconds=roots_seconds,
                real_pole_omission_negative_control_panels=missed,
                unresolved_set_index_sha256=sha256(np.asarray(targets,dtype='<u4').tobytes()).hexdigest(),
                diagnosed_coefficients=len(records),old_time_panels_per_coefficient=len(ages)-1,
                coefficients_with_negative_real_release_pole=sum(r['real_release_pole'] is not None for r in records),
                fixed_rule_completed_coefficients=sum(r['fixed_mathematical_Gauss48_remainder_upper'] is not None for r in records),
                fixed_rule_uncertified_coefficient_time_panels=sum(r['old_panel_count']-r['certified_old_panel_count'] for r in records),
                minimum_root_distance_over_old_panels_lower=str(min(arb(r['min_old_panel_root_distance_lower']).lower() for r in records)),
                real_pole_closest_to_integration_start=str(max(arb(r['real_release_pole']).upper() for r in records if r['real_release_pole'] is not None)),
                longitudinal_root_distance_over_old_panels_lower=str(min(arb(r['release_and_two_longitudinal_minimum_root_lower'][i]).lower() for r in records for i in (1,2))),
                controls=analytic_controls(),coefficient_records=records,elapsed_seconds=monotonic()-start)
    report['diagnostic_work']=[]
    for j,target in enumerate(TARGETS):
        items=[r['refinements'][j] for r in records]
        nodes=sum(v['panels_after_refinement'] for v in items)*48
        report['diagnostic_work'].append(dict(
            target=target,all_coefficients=len(items),
            coefficient_panels_after=sum(v['panels_after_refinement'] for v in items),
            coefficients_requiring_subdivision=sum(v['old_panels_split']>0 for v in items),
            original_coefficient_panels_split=sum(v['old_panels_split'] for v in items),
            max_depth=max(v['max_level'] for v in items),
            count_mathematical_nodes=nodes,added_nodes=nodes-len(records)*(len(ages)-1)*48,
            remainder_bound_max=str(max(arb(v['whole_remainder_upper']).upper() for v in items))
        ))
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
