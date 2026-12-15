"""Condense signed interval differences and formal gates without new solves."""
import json
from pathlib import Path
import sys

from flint import arb


def magnitude(bounds):
    left=arb(bounds["lower"]).lower()
    right=arb(bounds["upper"]).upper()
    return abs(left.union(right)).upper()


def row_name(r):
    return r["wing_quantity"],r["drive"]


def main(source):
    result=json.loads(source.read_bytes())
    all_axes=result["axes"]
    fields=("signed_amplitude_relative_percent","signed_phase_deg")
    reduced={}
    for axis,data in all_axes.items():
        rows=data["observations"]
        if len(rows)!=16:
            raise ValueError("The sixteen archived observations are mandatory")
        r={}
        for subset in ("coarse_increment","new_increment","semi_infinite_new_increment"):
            r[subset]={}
            for f in fields:
                which=max(rows,key=lambda q:magnitude(q[subset][f]))
                r[subset][f]=dict(owner=row_name(which),upper=str(magnitude(which[subset][f])))
        for c in ("phase_contraction","log_amplitude_contraction",
                  "semi_infinite_phase_contraction","semi_infinite_log_amplitude_contraction"):
            r[c]={key:sum(row[c][key] for row in rows) for key in (
                "latest_increment_exceeds_whole_axis_budget","candidate_single_q_cannot_prove_budget",
                "finer_single_q_cannot_prove_budget","strict_pair_excludes_common_limit")}
        r["semi_infinite_first_increment_exceeds_joint_headroom_count"]=sum(
            row["semi_infinite_first_increment_exceeds_joint_headroom"] for row in rows)
        target=("tail_My","main-pitch") if axis=="chord" else ("main_My","tail-pitch")
        r["primary"]=next(v for v in rows if row_name(v)==target)
        reduced[axis]=r
    for key in ("spatial_complex_remaining_si","spatial_budget_percent_of_baseline_lower"):
        numbers=[arb(r[key]).lower() for r in all_axes["chord"]["observations"]]
        reduced[key]=[str(min(numbers)),str(max(numbers))]
    mix={}
    for side in ("128m","semi_infinite"):
        r=max(result["earlier_mixed_rectangle"]["observations"],
              key=lambda row:magnitude(row[side]["relative_percent"]))
        mix[side]=dict(owner=row_name(r),relative_percent_upper=str(magnitude(r[side]["relative_percent"])))
    reduced["earlier_mixed"]=mix
    print(json.dumps(reduced,indent=2))


if __name__=="__main__":
    main(Path(sys.argv[1]))
