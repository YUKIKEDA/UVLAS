"""Threshold screening from certified finite-grid disks on two independent axes."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import arb

import certify_phase as phase
import combine_positive as bound
import positive_observations as observe

BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
PHASE_BUDGET=arb("0.6")
AMPLITUDE_RATIO_BUDGET=arb("1.01").log()
PAIR_AMPLITUDE_RATIO=(arb("1.01")/arb("0.99")).log()


def interval(lo,hi):
    if not hi>=lo:
        raise ValueError("Reversed endpoint enclosure")
    return lo.union(hi)


def packed(a):
    return dict(lower=str(a.lower()),upper=str(a.upper()))


def center_and_radius(observation,include_cutoff=False):
    e=bound.upper(observation["radius"])
    if include_cutoff:
        e=(e+bound.upper(observation["cutoff_radius"])).upper()
    return bound.complex_ball(observation["center"]),e


def central(repo):
    p=repo/BASE/"dihedral-m16n64-continuous-v1"
    dual=bound.read(p/"dual-ideal.json")
    operator=bound.read(p/"operator-ideal.json")
    if operator["archive_sha256"]!=dual["archive_sha256"] or (
            operator["case"]!=dual["case"] or not operator["full"]):
        raise ValueError("Main 5-degree proof owner changed")
    k=bound.upper(dual["inverse"]["original_upper"])
    delta=bound.upper(operator["operator_delta_upper"])
    tail=bound.read(p/"tail.json")
    rows=[]
    for v,cutoff,joint in zip(dual["residuals"]["observables"],
                              tail["bounds"]["ideal"]["observations"],
                              tail["positive128_to_ideal_infinite"],strict=True):
        if any(v[j]!=cutoff[j] or v[j]!=joint[j] for j in ("wing_quantity","drive")):
            raise ValueError("Baseline has a different corrector owner")
        c,r=bound.observation(v,k,delta)
        extra=bound.upper(cutoff["cutoff_absolute_upper"])
        # One amplitude scale and one absolute sum for the final inequality.
        # If the additional spatial difference is S, both budgets are guaranteed
        # by (already_spent + S)/(abs(C) - r - extra - S) <= 0.01.
        alpha=(abs(c).lower()-r-extra).lower()
        spent=bound.upper(joint["absolute_upper"])
        allowed=((arb("0.01")*alpha-spent)/arb("1.01")).lower()
        if not allowed>0:
            raise ValueError("No baseline spatial remainder budget")
        rows.append(dict(wing_quantity=v["wing_quantity"],drive=v["drive"],
                         center=observe.rz(c),radius=str(r),cutoff_radius=str(extra),
                         spatial_complex_remaining_si=str(allowed),
                         spatial_budget_percent_of_baseline_lower=str((100*allowed/alpha).lower())))
    return dict(case=[5,16,64],observations=rows)


def amplitude(c,e):
    m=abs(c)
    lo=(m.lower()-e).lower()
    if not lo>0:
        raise ValueError("Observation disk does not exclude zero")
    return interval(lo,(m.upper()+e).upper())


def increment(left,right,include_cutoff=False):
    a,ea=center_and_radius(left,include_cutoff)
    b,eb=center_and_radius(right,include_cutoff)
    ma,mb=amplitude(a,ea),amplitude(b,eb)
    amplitude_diff=(mb/ma-1)*100
    log_diff=mb.log()-ma.log()
    relative_direction=(b/a).arg()
    uncertainty=((ea/abs(a).lower()).asin()+(eb/abs(b).lower()).asin()).upper()
    if not abs(relative_direction).upper()+uncertainty<phase.PI:
        raise ValueError("Phase pair intersects the branch cut")
    theta=interval((relative_direction.lower()-uncertainty).lower(),
                   (relative_direction.upper()+uncertainty).upper())*180/phase.PI
    width=abs(b-a)
    absolute=interval(max(arb(0),(width.lower()-ea-eb).lower()),(width.upper()+ea+eb).upper())
    values=dict(signed_amplitude_relative_percent=packed(amplitude_diff),
                signed_phase_deg=packed(theta),absolute_log_amplitude_delta=packed(abs(log_diff)),
                absolute_complex_si=packed(absolute))
    return values,abs(theta),abs(log_diff)


def contraction(early,late,budget,pair_budget):
    # Given all subsequent signed increments bounded geometrically in magnitude,
    # a sufficient tail bound after the candidate is late/(1-q), while after the
    # next observed grid it is late*q/(1-q).  The same q starting with the two
    # observed increments must be at least late/early.
    lower=late.lower()/early.upper() if early.upper()>0 else None
    upper=late.upper()/early.lower() if early.lower()>0 else None
    permissible_at_candidate=1-late/budget
    permissible_at_next=budget/(budget+late)
    return dict(early=packed(early),late=packed(late),budget=str(budget),
                necessary_q_lower_for_observed_pair=None if lower is None else str(lower.lower()),
                upper_observed_ratio=None if upper is None else str(upper.upper()),
                candidate_q_ceiling=packed(permissible_at_candidate),
                finer_q_ceiling=packed(permissible_at_next),
                latest_increment_exceeds_whole_axis_budget=late.lower()>budget.upper(),
                candidate_single_q_cannot_prove_budget=lower is not None and (
                    lower.lower()>permissible_at_candidate.upper()),
                finer_single_q_cannot_prove_budget=lower is not None and (
                    lower.lower()>permissible_at_next.upper()),
                strict_pair_excludes_common_limit=late.lower()>pair_budget.upper())


def read_axis(output,m,n):
    data=bound.read(output/f"m{m}n{n}"/"observable.json")
    if data["case"]!=[5,m,n] or len(data["observations"])!=16:
        raise ValueError("Wrong 5-degree axis output")
    return data


def vanishing_factor(grids):
    """Finite sampled values impose no mathematical tail bound by themselves."""
    points=[(Fraction(8,m),Fraction(32,n)) for m,n in grids]
    def weight(x,y):
        value=Fraction(1)
        for a,b in points:
            value*=(x-a)**2+(y-b)**2
        return value
    normalization=weight(Fraction(0),Fraction(0))
    if normalization==0 or any(weight(*p) for p in points):
        raise ValueError("Finite-grid continuation negative control did not vanish")
    return dict(sampled_grids=grids,zero_at_all_samples=True,unit_at_joint_limit=True,
                exact_pre_normalization_limit=str(normalization))



def earlier_rectangle(output,base):
    cases=[read_axis(output,m,n)["observations"] for m,n in ((8,32),(8,64),(16,32))]
    rows=[]
    for a,b,c,d in zip(*cases,base["observations"],strict=True):
        fields=("wing_quantity","drive")
        if any(z[k]!=d[k] for z in (a,b,c) for k in fields):
            raise ValueError("The first mixed rectangle changed observation owners")
        row={k:d[k] for k in fields}
        for desc,cutoff in (("128m",False),("semi_infinite",True)):
            (x,ex),(y,ey),(z,ez),(t,et)=(center_and_radius(f,cutoff) for f in (a,b,c,d))
            center=t-z-y+x
            radius=(ex+ey+ez+et).upper()
            original=abs(center)
            finite=interval(max(arb(0),(original.lower()-radius).lower()),
                            (original.upper()+radius).upper())
            row[desc]=dict(absolute_complex_si=packed(finite),
                           relative_percent=packed(100*finite/amplitude(t,et)))
        rows.append(row)
    return dict(grids=[[8,32],[8,64],[16,32],[16,64]],observations=rows)


def main(repo,output):
    base=central(repo)
    grouped={}
    for axis,(before,after) in {"chord":((8,64),(32,64)),"span":((16,32),(16,128))}.items():
        old=read_axis(output,*before)
        fine=read_axis(output,*after)
        rows=[]
        for a,b,c in zip(old["observations"],base["observations"],fine["observations"],strict=True):
            fields=("wing_quantity","drive")
            if any(a[k]!=b[k] or c[k]!=b[k] for k in fields):
                raise ValueError("Axis certificate retained a different observation")
            early,p1,a1=increment(a,b)
            late,p2,a2=increment(b,c)
            _,s1,t1=increment(a,b,True)
            semi,s2,t2=increment(b,c,True)
            rows.append(dict(**{k:b[k] for k in fields},coarse_increment=early,new_increment=late,
                             phase_contraction=contraction(p1,p2,PHASE_BUDGET,2*PHASE_BUDGET),
                             log_amplitude_contraction=contraction(a1,a2,AMPLITUDE_RATIO_BUDGET,PAIR_AMPLITUDE_RATIO),
                             semi_infinite_new_increment=semi,
                             semi_infinite_phase_contraction=contraction(s1,s2,PHASE_BUDGET,2*PHASE_BUDGET),
                             semi_infinite_log_amplitude_contraction=contraction(
                                 t1,t2,AMPLITUDE_RATIO_BUDGET,PAIR_AMPLITUDE_RATIO),
                             semi_infinite_first_increment_exceeds_joint_headroom=(
                                 arb(semi["absolute_complex_si"]["lower"]).lower()>
                                 arb(b["spatial_complex_remaining_si"]).upper()),
                             spatial_complex_remaining_si=b["spatial_complex_remaining_si"],
                             spatial_budget_percent_of_baseline_lower=b[
                                 "spatial_budget_percent_of_baseline_lower"]))
        grouped[axis]=dict(grids=[old["case"],base["case"],fine["case"]],observations=rows)
    budget_core=bound.read(repo/BASE/"dihedral-m16n64-continuous-v1"/"tail.json")[
        "positive128_to_ideal_infinite"]
    print(json.dumps(dict(angle=5,length_m=128,core_m=0,axes=grouped,
                          prior_fixed_grid_core_and_length=budget_core,
                          earlier_mixed_rectangle=earlier_rectangle(output,base),
                          upcoming_mixed_rectangle=[[16,64],[16,128],[32,64],[32,128]],
                          unresolved_mixed_vertex=[32,128],
                          finite_grid_limit_negative=vanishing_factor(
                              ((8,32),(8,64),(16,32),(16,64),(32,64),(16,128)))),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    main(a.repo,a.output)
