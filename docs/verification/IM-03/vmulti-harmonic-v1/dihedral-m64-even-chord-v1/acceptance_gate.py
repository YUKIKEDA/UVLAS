"""Separate the M32 rate obstruction from an unqualified M64 candidate."""
import argparse
import json
from pathlib import Path

from flint import arb

import certify_phase as phase
import compare_axes as axes
import combine_positive as bound


def monotone_step(b,d):
    l,h=d.lower(),d.upper()
    p,q=b.lower(),b.upper()
    return axes.interval((p*l/(p+l)).lower(),(q*h/(q+h)).upper())


def rate(b,d):
    p,q=b.lower(),b.upper()
    return axes.interval((p/(p+d.upper())).lower(),(q/(q+d.lower())).upper())


def main(path):
    evidence=bound.read(path)
    if evidence["case"]!=[5,64,128] or not evidence["one_geometric_rate_for_m32_refuted"]:
        raise ValueError("The 5-degree even M64 evidence changed")
    r=evidence["observation"]
    pp=evidence["comparison_to_m32"]["signed_phase_deg"]
    step=abs(axes.interval(arb(pp["lower"]).lower(),arb(pp["upper"]).upper()))
    alpha=(abs(bound.complex_ball(r["center"])).lower()-bound.upper(r["radius"])).lower()
    cutoff=(abs(bound.complex_ball(r["tail_center"])).upper()+bound.upper(r["tail_radius"])).upper()
    if not alpha>cutoff:
        raise ValueError("Missing semi-infinite amplitude denominator")
    phase_limit=axes.PHASE_BUDGET
    amplitude_limit=arb("0.01")
    beta=min(amplitude_limit,(phase_limit*phase.PI/180).sin())
    known_phase=(cutoff/alpha).asin()*180/phase.PI
    remaining_phase=(phase_limit-known_phase.upper()).lower()
    absolute_constraint=(beta*alpha-cutoff).lower()
    optimistic_space=(absolute_constraint/(1+beta)).lower()
    previous_m32=1-step/phase_limit
    result=dict(observation=dict(wing_quantity=r["wing_quantity"],drive=r["drive"]),
                known_ideal_128_to_infinite_abs_upper_nm=str(cutoff),
                known_ideal_128_to_infinite_phase_deg_upper=str(known_phase.upper()),
                same_grid_ideal_infinite_amplitude_lower_nm=str(alpha),
                candidate_m64_spatial_plus_other_after_known_cutoff_rhs_nm=str(absolute_constraint),
                candidate_m64_optimistic_space_only_ceiling_nm=str(optimistic_space),
                m64_later_rate_using_entire_phase_budget=axes.packed(rate(phase_limit,step)),
                m64_later_rate_with_only_known_cutoff_reserved=axes.packed(rate(remaining_phase,step)),
                m64_next_phase_increment_using_entire_budget=axes.packed(monotone_step(phase_limit,step)),
                m64_next_phase_increment_with_only_known_cutoff_reserved=axes.packed(monotone_step(remaining_phase,step)),
                m32_stricter_rate_starting_after_known_m64_step=axes.packed(previous_m32),
                new_required_axes=dict(chord_first=[128,128],span_first=[64,256],mixed_corner=[128,256]),
                amp_percent_budget="1",phase_deg_budget="0.6")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("m64_result",type=Path)
    main(p.parse_args().m64_result)
