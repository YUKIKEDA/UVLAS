"""Prove finite-grid obstructions after the exact positive-core product checks pass."""
from fractions import Fraction as Q
from hashlib import sha256
from math import isfinite
import json
from pathlib import Path
import sys

from verified_inputs import (AMP, FROZEN_HASH, GRID_MANIFEST_HASH, KEYS, PHASE, PI_HI,
                             angle_bound, check, common_limit, phase_greater, read_verified,
                             separate_target, squared)

RADII = {'normal': Q(6, 100_000_000), 'small': Q(6, 1_000_000_000_000)}
CASES = [(a,m,n) for a in (0,5) for m,n in ((4,16),(8,32))]
STEP = Q(1,1_000_000)


def verify_pi_bound():
    # Machin's formula. The alternating-series remainder lies between zero and
    # the first omitted term with its sign.
    def atan_bounds(denominator, terms):
        partial = sum((Q((-1)**i, (2*i+1)*denominator**(2*i+1))
                       for i in range(terms)), Q())
        other = partial + Q((-1)**terms, (2*terms+1)*denominator**(2*terms+1))
        return min(partial, other), max(partial, other)

    _, a_upper = atan_bounds(5, 28)
    b_lower, _ = atan_bounds(239, 10)
    if 16*a_upper - 4*b_lower >= PI_HI:
        raise ValueError('The rational pi upper bound is unproved')


def checked_log(path, radius):
    raw = path.read_bytes()
    if path.suffix == '.json':
        archived = json.loads(raw)
        raw = archived['stdout'].encode('utf-8')
        if sha256(raw).hexdigest() != archived['stdout_sha256']:
            raise ValueError('The archived log differs from its raw stdout digest')
    if b'in 4 test cases)' not in raw or b'All tests passed' not in raw:
        raise ValueError('Missing passing focused product run')
    records = [json.loads(line.split(b'V-MULTI ',1)[1]) for line in raw.splitlines()
               if line.startswith(b'V-MULTI {')]
    if sorted(tuple(r['case']) for r in records) != CASES:
        raise ValueError('Unexpected cases in focused product run')
    values = [p[label] for row in records for d in row['drives'] for p in d['wing_loads']
              for label in ('ideal_fz_relative','ideal_my_relative')]
    if len(values) != 64 or not all(isfinite(v) and 0 <= Q(v) <= radius for v in values):
        raise ValueError('Incomplete printed diagnostic')
    return {'sha256':sha256(raw).hexdigest(), 'printed_max_relative':max(values)}


def phase_radius(r):
    """Larger reference radius can still use the same proved cubic inverse bound."""
    x = r + r**3
    if not 0 <= r <= Q(1,20) or x - x**3/6 < r:
        raise ValueError('Unsupported reference radius')
    return x


def needed_radius(x, y, product_radius):
    """Certified lower bound on reference radius needed to reconcile this target."""
    # The true limiting magnitude permitted by the product is in [lo,hi] |x|.
    # A reference disk gives a second interval [(1-r)|y|,(1+r)|y|].
    x2, y2 = squared(x), squared(y)
    lo, hi = (1-product_radius)/(1+AMP), (1+product_radius)/(1-AMP)
    def amplitude(r):
        return x2*lo**2 > y2*(1+r)**2 or y2*(1-r)**2 > x2*hi**2
    def phase(r):
        return phase_greater(x,y,PHASE*PI_HI + angle_bound(product_radius) + phase_radius(r))
    def verified_exclusion(compare):
        left, right = 0, 50_000
        if not compare(Q()):
            return 0
        while right-left > 1:
            middle = (left+right)//2
            if compare(middle*STEP):
                left = middle
            else:
                right = middle
        return left
    return verified_exclusion(amplitude), verified_exclusion(phase)


def reference_result(anchor, fine, product_radius):
    rows = []
    for wing, name in enumerate(('main','tail')):
        for quantity, label in enumerate(('Fz','My')):
            for drive, key in enumerate(KEYS):
                x = tuple(map(Q,anchor[wing][quantity][drive]))
                y = tuple(map(Q,fine[wing][quantity][drive]))
                a,p = needed_radius(x,y,product_radius)
                rows.append({'wing':name,'quantity':label,'drive':key,
                             'amplitude_lower_ppm':a,'phase_lower_ppm':p})
    return rows


def main(repo, normal, small):
    verify_pi_bound()
    logs = {key:checked_log(path, RADII[key]) for key,path in
            {'normal':normal,'small':small}.items()}
    frozen = read_verified(repo/'tests/aero/fixtures/vmulti-harmonic-ideal-v1.json', FROZEN_HASH)
    grids = repo/'docs/verification/IM-03/vmulti-harmonic-v1/grid-axes-v1'
    registered = read_verified(grids/'manifest.json', GRID_MANIFEST_HASH)
    res = grids/'d0-m16-n64.json'
    fine = read_verified(res, registered['artifacts'][str(res.relative_to(repo))])['loads']
    q = {tuple(row['case']):row['loads'] for row in frozen['records']}
    results = {}
    for key,radius in RADII.items():
        results[key] = {}
        for a in (0,5):
            results[key][f'd{a}'] = check(q[a,4,16],q[a,8,32],
                                         lambda x,y:common_limit(x,y,radius,radius))
        results[key]['d0_M8N32_vs_ideal_M16N64'] = check(
            q[0,8,32],fine,lambda x,y:separate_target(x,y,radius))
        results[key]['necessary_ideal_M16N64_relative_radius_lower'] = reference_result(
            q[0,8,32],fine,radius)
    print(json.dumps({'logs':logs, 'product_radius_exact':{k:str(v) for k,v in RADII.items()},
                      'same_frozen_grid_positive_core_product_difference_relative_bound':
                          str(sum(RADII.values())),
                      'results':results},indent=2,allow_nan=False))


if __name__ == '__main__':
    main(*map(Path,sys.argv[1:]))
