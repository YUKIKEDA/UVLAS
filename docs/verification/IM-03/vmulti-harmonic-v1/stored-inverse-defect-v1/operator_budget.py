"""Conditional total continuous-operator width that fits the recorded phase disk."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import acb,arb,ctx
import numpy as np

ctx.prec=96
CANDIDATE_SHA='1384db7ee392c273498688e16617d0c81fd147f44a08a0df0c5fcba69c2e8931'
Q48_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'
BASE=Path('docs/verification/IM-03/vmulti-harmonic-v1')


def upper(x):
    return str(x.upper())


def main(repo,certificate,directions):
    result=json.loads(certificate.read_bytes())
    if result['original_size']!=8192 or result['matrix_sha256']!=Q48_SHA:
        raise ValueError('Wrong complete archived matrix certificate')
    k=arb(result['exact_original_Q48_inverse_norm_inf_upper']).upper()
    prior=repo/BASE/'observable-dual-phase-pilot-v1/m32.json'
    data=prior.read_bytes()
    finite=result['whole_original_observable']
    if sha256(data).hexdigest()!=finite['original_reused_residual_sha256']:
        raise ValueError('Wrong archived primal/dual residual')
    residual=json.loads(data)
    with np.load(directions,allow_pickle=False) as f:
        x,z=(f[key] for key in ('x','z'))
    digest=sha256(x.astype('<c16',copy=False).tobytes()+z.astype('<c16',copy=False).tobytes()).hexdigest()
    if digest!=CANDIDATE_SHA:
        raise ValueError('The candidate norm belongs to a different archived pair')
    def exact(a):
        return acb(arb(float(a.real)),arb(float(a.imag)))
    xinf=max(abs(exact(v)).upper() for v in x)
    zone=sum(abs(exact(v)).upper() for v in z).upper()
    rp=arb(residual['residual_norminf']).upper()
    rd=arb(residual['dual_defect_norm1']).upper()
    offset=(arb(residual['nominal_load_gap'])+arb(residual['dual_residual_action'])).upper()
    radius=arb(finite['radius_for_local_0_036008_degrees_lower']).lower()

    def price(epsilon):
        product=(k*epsilon).upper()
        if not product<1:
            return None
        finite_gain=(k/(1-product)).upper()
        bound=(offset+epsilon*zone*xinf
               +finite_gain*(rp+epsilon*xinf)*(rd+epsilon*zone)).upper()
        return bound,finite_gain

    lo,hi=arb(0),arb(1)
    for _ in range(72):
        mid=(lo+hi)/2
        p=price(mid)
        if p is not None and p[0]<=radius:
            lo=mid
        else:
            hi=mid
    best=price(lo)
    if best is None or not best[0]<=radius or (price(hi) is not None and price(hi)[0]<=radius):
        raise ValueError('Diagnostic budget boundary did not separate')
    print(json.dumps(dict(
        scope='Conditional sufficient bound on the entire continuous-minus-Q48 operator infinity norm; '
              'unknown actual continuous width. Exact same already reconstructed rhs and observation assumed.',
        candidate_sha256=digest,original_Q48_inverse_norm_upper=upper(k),
        represented_gamma_inf_upper=upper(xinf),dual_candidate_l1_upper=upper(zone),
        epsilon_infty_sufficient_lower=str(lo.lower()),
        epsilon_infty_first_unproven_upper=str(hi.upper()),
        certified_gain_if_epsilon_passes_upper=upper(best[1]),
        phase_disk_radius_lower=str(radius),
        whole_sufficient_load_radius_upper=upper(best[0])),indent=2))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
