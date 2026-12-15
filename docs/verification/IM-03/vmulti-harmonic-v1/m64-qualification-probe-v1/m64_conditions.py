"""M64 phase acceptance conditions without assuming inverse or matrix error."""
import argparse
import json
from pathlib import Path

from flint import arb, ctx

import certify_phase as phase

ctx.prec=96
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")


def exact_fraction(text):
    a,b=text.split("/")
    return arb(int(a))/int(b)


def main(repo):
    root=repo/BASE
    ref=json.loads((root/"horizontal-m64-chord-extension-v1/chord.json").read_bytes())
    target=next(v for v in ref["observations"] if (v["wing"],v["quantity"],v["drive"])==("tail","My","main-pitch"))
    prev=exact_fraction(target["exact_phase_intervals_deg"]["previous"][1]).upper()
    new=exact_fraction(target["exact_phase_intervals_deg"]["next"][0]).lower()
    ind=json.loads((root/"dynamic-all-mirror-continuous-v1/observable.json").read_bytes())
    m32=arb(ind["phase_upper_deg"]).upper()
    official=arb("0.036008")
    gamma=(prev+official+m32).upper()
    condition=(arb("0.6")*gamma/(arb("0.6")+gamma)).upper()
    minimum_new=(new-m32-official).lower()
    observation_margin=(minimum_new-condition).lower()

    raw=json.loads((root/"observable-dual-phase-pilot-v1/m64.json").read_bytes())
    rhs=phase.inputs(phase.geometry(64,128)[-1])
    b=max(abs(rhs[i,1]).upper() for i in range(rhs.nrows()))
    val=lambda key:arb(raw[key]).upper()
    rp=val("residual_norminf")
    rd=val("dual_defect_norm1")
    z=val("dual_norm1")
    off=(val("nominal_load_gap")+val("dual_residual_action")).upper()
    disk=arb(raw["phase_disk_radius_nm"]).lower()
    cases=[]
    for k_candidate in (5,10,25,50,100,1000):
        k=arb(k_candidate)
        # Qg=b-r, hence one rigorous conditional gamma norm without a new LU.
        x=(k*(b+rp)).upper()
        def price(delta):
            ke=(k*delta).upper()
            if not ke<1:
                return None
            return (off+delta*x*z+k/(1-ke)*(rp+delta*x)*(rd+delta*z)).upper()
        lo,hi=arb(0),arb(1)
        for _ in range(70):
            mid=(lo+hi)/2
            radius=price(mid)
            if radius is not None and radius<=disk:
                lo=mid
            else:
                hi=mid
        cases.append(dict(conditional_Q48_inverse_upper=k_candidate,
                          gamma_inf_upper=str(x),
                          sufficient_full_operator_row_l1_lower=str(lo.lower()),
                          load_radius_at_one_micro_inv_m=str(price(arb("1e-6")))))
    print(json.dumps(dict(
        rhs_inf_upper=str(b),phase_load_disk_lower=str(disk),
        adopted_each_phase_width_deg="0.036008",
        known_M32_phase_width_upper_deg=str(m32),
        observed_first_chord_increment_upper_deg=str(prev),
        observed_second_chord_increment_lower_deg=str(new),
        conservative_gamma_upper_deg=str(gamma),
        conservative_new_lower_deg=str(minimum_new),
        conservative_threshold_upper_deg=str(condition),
        conditional_positive_observation_margin_deg=str(observation_margin),
        phase_requirements_if_Q48_inverse_is_given=cases),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
