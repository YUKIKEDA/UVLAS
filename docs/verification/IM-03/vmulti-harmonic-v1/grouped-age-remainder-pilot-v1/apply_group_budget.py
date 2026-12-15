"""Propagate already-certified group radii through primal and dual weights."""
from pathlib import Path
import json
import sys

from flint import arb

from group_age_bound import candidates,group_indices


def main(repo,pilot_path):
    pilot=json.loads(pilot_path.read_bytes())
    x,z,_,columns=candidates(repo)
    receivers,sources=group_indices()
    rr={tuple(g[:3]):g[3] for g in receivers}
    ss={tuple(g[:2]):g[2] for g in sources}
    x_weights={key:sum(abs(x[columns[j]]).upper() for j in group).upper() for key,group in ss.items()}
    z_weights={key:sum(abs(z[j]).upper() for j in group).upper() for key,group in rr.items()}
    row_bounds={key:arb(0) for key in rr}
    contraction=arb(0)
    dual_l1=arb(0)
    coarse_rounding=0
    for info in pilot['group_details']:
        if info['mode']=='direct interval fallback':
            continue
        rows,source=map(tuple,(info['receiver_group'],info['strip_group']))
        # Parse the recorded enclosing decimal ball and take its upper endpoint.
        error=arb(info['age_error_upper']).upper()
        row_bounds[rows]+=(error*x_weights[source]).upper()
        contraction+=(error*z_weights[rows]*x_weights[source]).upper()
        dual_l1+=(error*z_weights[rows]*len(ss[source])).upper()
        coarse_rounding+=1
    prior=arb(pilot['weighted_remainder_upper'])
    if not abs(contraction-prior).upper()<arb('1e-23'):
        raise ValueError('Aggregated coefficient count or weight differed from the independent entry accumulation')
    print(json.dumps(dict(
        scope='Only continuous-minus-hybrid truncation budgets of eligible groups; direct fallback carries its own ball.',
        group_products=coarse_rounding,
        primal_residual_linfty_upper=str(max(v.upper() for v in row_bounds.values())),
        dual_residual_l1_upper=str(dual_l1.upper()),
        weighted_bilinear_upper=str(contraction.upper()),
        excluded_fallback_coefficients=pilot['direct_fallback_coefficients']),indent=2))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
