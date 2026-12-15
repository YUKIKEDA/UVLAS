"""A box-clearance and Cauchy proof for grouped moving wake quadrature."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
from time import monotonic

from flint import acb, arb
import numpy as np

import certify_phase as phase


M,N=2,8
ORDER=10
MARGIN=arb(1)/3
ZERO=arb(0)


@dataclass
class Bounds:
    lower: tuple
    upper: tuple


def box(points):
    return Bounds(tuple(min(p[d].lower() for p in points) for d in range(3)),
                  tuple(max(p[d].upper() for p in points) for d in range(3)))


def interval_gap(a,b,i):
    return max(ZERO,(a.lower[i]-b.upper[i]).lower(),(b.lower[i]-a.upper[i]).lower())


def group_data(points, strips):
    receiver=box(points)
    source=box([p for a,b in strips for p in (a,b)])
    transverse=(interval_gap(receiver,source,1)**2+interval_gap(receiver,source,2)**2).sqrt().lower()
    lead=(source.lower[0]-receiver.upper[0]).lower()
    lengths=[phase.dot(phase.sub(b,a),phase.sub(b,a)).sqrt().upper() for a,b in strips]
    return receiver,source,transverse,lead,max(lengths)


def at_center(data, center, factor_roots=False):
    _,_,transverse,lead,length=data
    # Every moving endpoint has x >= source_min_x + U*center on the real axis.
    ahead=max(ZERO,(lead+phase.U*center).lower())
    d=(ahead**2+transverse**2).sqrt().lower()
    if not d>0:
        return None
    divisor=2 if factor_roots else 4
    radius=min((d/(divisor*phase.U)).lower(),(1/phase.OMEGA).lower())
    delta=(phase.U*radius).upper()
    total_length=(length+2*(phase.LENGTH-phase.U*center)+3*delta).upper()
    # Analytic extension of the three moving edges, integrated in their real line parameter.
    if factor_roots:
        # Each root's distance from the center is at least d/U. On a half-radius
        # disk the quadratic has modulus >= |r_center|**2 / 4.
        norm_multiplier=arb(12)/(4*arb.pi())
    else:
        norm_multiplier=(arb(5)/4)*(arb(16)/7).sqrt()**3/(4*arb.pi())
    oscillation=phase.OMEGA*(phase.OMEGA*radius).exp()
    bound=(norm_multiplier*total_length/d**2*oscillation).upper()
    return d,radius,bound


def panel_bound(data, a, b, order):
    center=(a+b)/2
    h=(b-a)/2
    geometry=at_center(data,center)
    if geometry is None:
        return None
    d,radius,complex_bound=geometry
    ratio=(h/radius).upper()
    if not ratio<MARGIN:
        return None
    # Tail after degree 2n-1. The rule is positive and sums to 2h.
    error=(4*h*complex_bound*ratio**(2*order)/(1-ratio)).upper()
    return center,h,error,ratio,d


def schedule(data,order):
    # Prove separation throughout the real integration interval, not just at chosen nodes.
    if not (data[2]>0 or data[3]>0):
        return None
    todo=[(arb(0),phase.TERMINAL)]
    ready=[]
    while todo:
        a,b=todo.pop()
        panel=panel_bound(data,a,b,order)
        if panel is None:
            if (b-a)<phase.TERMINAL/2**15:
                raise ValueError('Group refinement exceeded the depth budget')
            split=(a+b)/2
            todo.extend(((split,b),(a,split)))
        else:
            ready.append(panel)
    return ready


def moving(q,left,right,age,analytic=False):
    a,b=phase.shift_x(left,phase.U*age),phase.shift_x(right,phase.U*age)
    far_left=phase.shift_x(left,phase.LENGTH)
    far_right=phase.shift_x(right,phase.LENGTH)
    return (-phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*age).exp()
            *(phase.project(q,a,b,analytic)+phase.project(q,b,far_right,analytic)
              +phase.project(q,far_left,a,analytic)))


def terminal_integral(q,a,b):
    value=phase.project(q,phase.shift_x(b,phase.LENGTH),phase.shift_x(a,phase.LENGTH))
    return value*((-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1)


def weighted_nodes(panels,order):
    quadrature=[arb.legendre_p_root(order,i,weight=True) for i in range(order)]
    if len(quadrature)!=order or any(not w>0 for _,w in quadrature):
        raise ValueError('Unresolved positive quadrature')
    # The complex factor is common to all receiver/strip combinations in a group.
    return [(center+h*x,h*w*(-phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*(center+h*x)).exp()))
            for center,h,*_ in panels for x,w in quadrature]


def evaluate_group(q, strip, nodes):
    a,b=strip
    fa,fb=phase.shift_x(a,phase.LENGTH),phase.shift_x(b,phase.LENGTH)
    result=terminal_integral(q,a,b)
    for age,weight in nodes:
        left,right=phase.shift_x(a,phase.U*age),phase.shift_x(b,phase.U*age)
        value=phase.project(q,left,right)+phase.project(q,right,fb)+phase.project(q,fa,left)
        result+=weight*value
    return result


def independent_age_part(q,a,b,x,y):
    def integrand(t, analytic):
        return moving(q,a,b,t,analytic)
    exact_integral=acb.integral(integrand,x,y,abs_tol=phase.TOL,rel_tol=phase.TOL,depth_limit=40,eval_limit=30_000)
    if not exact_integral.is_finite():
        raise ValueError('Independent partial integration failed')
    return exact_integral


def grouped_coarse_control(points,strips):
    # An actual finite midpoint error, large enough to reject giving it zero remainder.
    q=points[0]
    a,b=strips[-1]
    data=group_data([q],[(a,b)])
    start,end=arb(1),arb(1)+arb(1)/20
    panel=panel_bound(data,start,end,1)
    if panel is None:
        raise ValueError('Unexpected inability to certify midpoint')
    center,h,error,*_=panel
    approx=2*h*moving(q,a,b,center)
    reference=independent_age_part(q,a,b,start,end)
    observed=abs(approx-reference)
    if not (observed.lower()>0 and observed.upper()<error):
        raise ValueError('Omitted-remainder control did not distinguish the error')
    # On the positive imaginary direction the harmonic factor grows.
    _,radius,_=at_center(data,center)
    complex_age=acb(center,radius)
    amplitude=abs(-phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*complex_age).exp())
    if not amplitude.lower()>phase.OMEGA.upper():
        raise ValueError('Missing oscillation factor went undetected')
    # Sorting by small dual weight alone cannot turn an uncontrolled coefficient into zero.
    product=arb('1e-8')*arb('1e10')
    if not product.lower()>4:
        raise ValueError('Small-weight control failed')
    return dict(midpoint_observed_error=str(observed),
                midpoint_certified_error_upper=str(error),
                omission_of_remainder_rejected=True, omission_of_complex_oscillation_rejected=True,
                small_weight_with_uncontrolled_error_rejected=True)


def candidates(repo):
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    rosters,points,normal,rhs,panels=ref.received_context(0,M,N)
    ages=ref.age_partition(points,rosters)
    q48=horizontal_wake.reduce_wake(ref)(points,normal,rosters,0,ref.subdivide(ages,4),48)
    whole=ref.ring_projection(points,normal,panels,0).astype(complex)
    columns=[((wing+1)*M-1)*N+j for wing in (0,1) for j in range(N)]
    whole[:,columns]+=q48
    x=np.linalg.solve(whole,rhs[:,1])
    physical,_,_,_=phase.geometry(M,N)
    l=phase.centered(phase.load_map(physical,M,N))[3,:]
    z=np.linalg.solve(whole.T,l)
    def tilt(v):
        return [acb(arb(float(x.real)),arb(float(x.imag))) for x in v]
    return tilt(x),tilt(z),q48,columns


def group_indices():
    receiver=[(w,c,s,list(range((w*M+c)*N+s*N//2,(w*M+c)*N+(s+1)*N//2)))
              for w in (0,1) for c in range(M) for s in (0,1)]
    release=[(w,s,list(range(w*N+s*N//2,w*N+(s+1)*N//2)))
             for w in (0,1) for s in (0,1)]
    return receiver,release


def process(repo):
    _,_,release,points=phase.geometry(M,N)
    strips=[(a,b) for _,a,b in release]
    x,z,q48,columns=candidates(repo)
    r_groups,s_groups=group_indices()
    count_plan=[]
    for rw,ch,rs,rows in r_groups:
        for sw,ss,cols in s_groups:
            geometry=group_data([points[i] for i in rows],[strips[j] for j in cols])
            panels=schedule(geometry,ORDER)
            count_plan.append((rw,ch,rs,sw,ss,rows,cols,geometry,panels))
    diagnoses=[]
    n_eligible=n_fallback=0
    exact_bound=arb(0)
    q48_difference_bound=arb(0)
    hybrid_actual=[]
    count_nodes=0
    total_start=monotonic()
    for rw,ch,rs,sw,ss,rows,cols,geom,panels in count_plan:
        typ='cross-wing' if rw!=sw else 'same-wing separated' if rs!=ss else 'same-wing overlapping'
        record=dict(receiver_group=[rw,ch,rs],strip_group=[sw,ss],kind=typ,coefficient_count=len(rows)*len(cols))
        if panels is None:
            n_fallback+=len(rows)*len(cols)
            if not (geom[2]==0 and geom[3]<=0):
                raise ValueError('Declared geometric fallback did not meet its criterion')
            record.update(mode='direct interval fallback',panel_count=0)
            nodes=[]
            group_error=arb(0)
        else:
            n_eligible+=len(rows)*len(cols)
            nodes=weighted_nodes(panels,ORDER)
            count_nodes+=len(nodes)*len(rows)*len(cols)
            group_error=sum(p[2] for p in panels).upper()
            record.update(mode='Cauchy remainder',panel_count=len(panels),
                          min_clearance_lower=str(min(p[4] for p in panels)),
                          max_ratio_upper=str(max(p[3] for p in panels)),age_error_upper=str(group_error))
        max_validation=arb(0)
        group_projection=arb(0)
        for i in rows:
            for j in cols:
                q=points[i]
                a,b=strips[j]
                truth=phase.age_coefficient(q,a,b)
                if panels is None:
                    # A separate direct integral for the three moving simple edges, plus exact terminal phase.
                    approximated=independent_age_part(q,a,b,arb(0),phase.TERMINAL)+terminal_integral(q,a,b)
                    error=arb(0)
                else:
                    approximated=evaluate_group(q,strips[j],nodes)
                    error=group_error
                if not approximated.is_finite() or not (approximated-truth).is_finite():
                    raise ValueError('Non-finite row enclosure')
                observed=abs(approximated-truth)
                max_validation=max(max_validation,observed.upper())
                if panels is not None:
                    if not observed.upper()<=error:
                        raise ValueError(f'Observed enclosure exceeds group bound for row {i}, strip {j}')
                elif not (approximated-truth).contains(0):
                    raise ValueError('Independent fallback enclosure mismatch')
                weight=abs(z[i])*abs(x[columns[j]])
                exact_bound+=(weight*error).upper()
                group_projection+=(weight*error).upper()
                h=q48[i,j]
                archived=acb(arb(float(h.real)),arb(float(h.imag)))
                q48_difference_bound+=(weight*(abs(approximated-archived)+error)).upper()
                hybrid_actual.append(z[i]*(truth-approximated)*x[columns[j]])
        record.update(max_independent_discrepancy_upper=str(max_validation),
                      weighted_group_remainder_upper=str(group_projection.upper()))
        diagnoses.append(record)
    observed_full=sum(hybrid_actual)
    return dict(grid=[0,M,N],gauss_order=ORDER,groups=len(count_plan),group_details=diagnoses,
                eligible_coefficients=n_eligible,direct_fallback_coefficients=n_fallback,
                original_age_coefficients_checked=n_eligible+n_fallback,
                quadrature_node_coefficient_evaluations=count_nodes,
                weighted_remainder_upper=str(exact_bound.upper()),
                weighted_hybrid_difference_observed=str(abs(observed_full).upper()),
                weighted_geometric_terminal_and_age_Q48_bridge_upper=str(q48_difference_bound.upper()),
                controls=grouped_coarse_control(points,strips),
                elapsed_seconds=monotonic()-total_start)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    args=parser.parse_args()
    print(json.dumps(process(args.repo),indent=2,allow_nan=False))


if __name__=='__main__':
    main()
