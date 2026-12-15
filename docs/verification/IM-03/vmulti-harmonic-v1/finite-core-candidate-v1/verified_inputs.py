"""Separate finite-grid acceptance comparisons using exact frozen Binary64 words."""
from fractions import Fraction as Q
from hashlib import sha256
import json

PI_HI = Q('3.14159265358979323846264338327951')
AMP = Q(1, 100)
PHASE = Q(1, 300)  # Radians, after scaling by pi.
FROZEN_HASH = '847cc69595dfddd66f4acb445f74c13f1bdc8f5423ac867e18241b603b580115'
GRID_MANIFEST_HASH = 'a3edb98b7ecf076b5032f1bcf0e8196e616d74465f9757d23bdc399aab3ca343'
KEYS = ('main-heave', 'main-pitch', 'tail-heave', 'tail-pitch')


def read_verified(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f'Changed evidence: {path.name}')
    return json.loads(raw)


def angle_bound(radius):
    """For radius <= 0.01, sin(radius+radius³) >= radius using its cubic lower bound."""
    x = radius + radius**3
    if not 0 <= radius <= AMP or x - x**3 / 6 < radius:
        raise ValueError('Unsupported phase disk radius')
    return x


def phase_greater(x, y, hi):
    """Certified separation if angle(x,y) > the nonnegative upper threshold hi."""
    if not 0 <= hi < Q(1, 10):
        raise ValueError('Angle bound outside the proved Taylor regime')
    a, b = x
    c, d = y
    dot = a*c + b*d
    if dot <= 0:
        return True
    tangent_upper = (hi - hi**3/6 + hi**5/120) / (1 - hi**2/2)
    return abs(a*d - b*c) > dot*tangent_upper


def squared(z):
    return sum(x*x for x in z)


def common_limit(x, y, r1, r2):
    """Can both disks contain values within A5-01 of one unknown common limit?"""
    # Each possible magnitude interval for the common limit is
    # [(1-r_i)|f_i|/(1+AMP), (1+r_i)|f_i|/(1-AMP)].
    x2, y2 = squared(x), squared(y)
    amp_excluded = (
        x2*((1-r1)*(1-AMP))**2 > y2*((1+r2)*(1+AMP))**2
        or y2*((1-r2)*(1-AMP))**2 > x2*((1+r1)*(1+AMP))**2
    )
    phase_excluded = phase_greater(x, y, 2*PHASE*PI_HI + angle_bound(r1) + angle_bound(r2))
    return amp_excluded, phase_excluded


def separate_target(x, y, radius):
    """Compare the product disk with one stored ideal target on a different grid."""
    x2, y2 = squared(x), squared(y)
    amp_excluded = (
        x2*(1-radius)**2 > y2*(1+AMP)**2 or x2*(1+radius)**2 < y2*(1-AMP)**2
    )
    phase_excluded = phase_greater(x, y, PHASE*PI_HI + angle_bound(radius))
    return amp_excluded, phase_excluded


def check(x, y, compare):
    entries = []
    for wing, name in enumerate(('main', 'tail')):
        for quantity, label in enumerate(('Fz', 'My')):
            for drive, key in enumerate(KEYS):
                a = tuple(map(Q, x[wing][quantity][drive]))
                b = tuple(map(Q, y[wing][quantity][drive]))
                if not squared(a) or not squared(b):
                    raise ValueError('Unresolved zero observation')
                amp, phase = compare(a,b)
                entries.append(dict(wing=name, quantity=label, drive=key,
                                    amplitude_excluded=amp, phase_excluded=phase))
    return dict(amplitude=sum(r['amplitude_excluded'] for r in entries),
                phase=sum(r['phase_excluded'] for r in entries),
                either=sum(r['amplitude_excluded'] or r['phase_excluded'] for r in entries),
                rows=entries)
