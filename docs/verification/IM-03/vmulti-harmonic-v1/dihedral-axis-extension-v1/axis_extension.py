"""Independent saved-word screening of three levels along each available grid axis."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import atan2, degrees, log2, sqrt
from pathlib import Path
import sys

BASE = Path('docs/verification/IM-03/vmulti-harmonic-v1')
FROZEN = Path('tests/aero/fixtures/vmulti-harmonic-ideal-v1.json')
MOTIONS = ['main-heave','main-pitch','tail-heave','tail-pitch']
QUANTITIES = ['Fz','My']
PI_HI = Q('3.14159265358979323846264338327951')
PI_LO = Q('3.14159265358979323846264338327950')
INPUT_HASHES = {
    FROZEN: '847cc69595dfddd66f4acb445f74c13f1bdc8f5423ac867e18241b603b580115',
    BASE/'grid-axes-v1/manifest.json': 'a3edb98b7ecf076b5032f1bcf0e8196e616d74465f9757d23bdc399aab3ca343',
    BASE/'dihedral-grid-axes-v1/manifest.json': 'dd94a6b6e107d2accaa9c9a02de768d75f9660ddc4c31cc04104938d76301824',
}
AXES = {'chord':((4,32),(8,32),(16,32)), 'span':((8,16),(8,32),(8,64))}


def verify_pi_bracket():
    def atan_bracket(d, n):
        partial = sum((Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(n)), Q())
        next_bound = partial + Q((-1)**n, (2*n+1)*d**(2*n+1))
        return min(partial, next_bound), max(partial, next_bound)

    # Machin's formula and the alternating arctangent series.
    a_lo, a_hi = atan_bracket(5, 28)
    b_lo, b_hi = atan_bracket(239, 10)
    if not PI_LO <= 16*a_lo-4*b_hi <= 16*a_hi-4*b_lo <= PI_HI:
        raise ValueError('Pi bracket is not certified')


def read(path, digest):
    data=path.read_bytes()
    actual=sha256(data).hexdigest()
    if actual != digest:
        raise ValueError(f'Saved source differs: {path.name}: {actual}')
    return json.loads(data)


def norm2(a):
    return a[0]**2 + a[1]**2


def diff(a,b):
    return a[0]-b[0],a[1]-b[1]


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def angle_over(a,b,n):
    theta_lo=n*PI_LO/300
    theta_hi=n*PI_HI/300
    lo=(theta_lo-theta_lo**3/6)/(1-theta_lo**2/2+theta_lo**4/24)
    hi=(theta_hi-theta_hi**3/6+theta_hi**5/120)/(1-theta_hi**2/2)
    inner=dot(a,b)
    off=abs(cross(a,b))
    if inner <= 0 or off > hi*inner:
        return True
    if off <= lo*inner:
        return False
    raise RuntimeError('Exact phase budget unresolved')


def trajectory(x,y,z):
    one,two=diff(y,x),diff(z,y)
    low,high=norm2(one),norm2(two)
    a,b=norm2(y),norm2(z)
    if min(low,high,a,b) <= 0:
        raise ValueError('Unresolved zero magnitude in spatial comparison')
    return dict(
        apparent_order=log2(float(low/high))/2,
        shrinks=high < low,
        acute=dot(one,two)>0,
        cosine=float(dot(one,two))/sqrt(float(low*high)),
        phase_degrees=degrees(atan2(float(cross(y,z)),float(dot(y,z)))),
        amplitude_percent=100*(1-sqrt(float(a/b))),
        phase_over_budget=angle_over(y,z,1),
        amplitude_over_budget=not (Q(99,100)**2*b <= a <= Q(101,100)**2*b),
        phase_excludes_common_limit=angle_over(y,z,2),
        amplitude_excludes_common_limit=max(a,b)>Q(101,99)**2*min(a,b))


def summary(rows):
    values = [row['apparent_order'] for row in rows]
    return dict(apparent_order=[min(values),max(values)],
                minimum_direction_cosine=min(row['cosine'] for row in rows),
                maximum_phase_degrees=max(abs(row['phase_degrees']) for row in rows),
                maximum_amplitude_percent=max(abs(row['amplitude_percent']) for row in rows),
                counts={key:sum(row[key] for row in rows) for key in (
                    'shrinks','acute','phase_over_budget','amplitude_over_budget',
                    'phase_excludes_common_limit','amplitude_excludes_common_limit')},
                either_excludes_common_limit=sum(row['phase_excludes_common_limit'] or
                                                 row['amplitude_excludes_common_limit'] for row in rows))


def main(repo, out):
    verify_pi_bracket()
    frozen=read(repo/FROZEN,INPUT_HASHES[FROZEN])
    frozen_records={tuple(row['case']):row for row in frozen['records']}
    report={}
    digests={}
    reference_sha='86a5226879f6a39e93dbc285d1ece4ba80023b37ad453f120ea0061f62f6c332'
    for angle, name in ((0,'grid-axes-v1'),(5,'dihedral-grid-axes-v1')):
        manifest_path=BASE/name/'manifest.json'
        manifest=read(repo/manifest_path,INPUT_HASHES[manifest_path])
        def grid(m,n):
            key=(angle,m,n)
            if key in frozen_records and angle == 5:
                return frozen_records[key]['loads']
            path=BASE/name/f'd{angle}-m{m}-n{n}.json'
            if str(path) in manifest['artifacts']:
                data=read(repo/path,manifest['artifacts'][str(path)])
            else:
                raw = (out/path.name).read_bytes()
                data = json.loads(raw)
                digests[path.name] = sha256(raw).hexdigest()
            meta=(
                data['case']==list(key) and data['core_radius_m']==0
                and data['motions']==MOTIONS and data['quantities']==QUANTITIES
                and data['flows_mps']==frozen['velocity_m_s']
                and data['wake_length_m']==frozen['wake_length_m']
                and data['omega_rad_s']==frozen['omega_rad_s']
                and data['moment_origin_m']==frozen['moment_origin_m']
                and data['reference_sha256']==reference_sha
                and data['frozen_observations_sha256']==INPUT_HASHES[FROZEN])
            if not meta:
                raise ValueError(f'Inputs differ for {key}')
            return data['loads']

        for axis, meshes in AXES.items():
            loads=tuple(grid(m,n) for m,n in meshes)
            rows=[]
            for w,wing in enumerate(('main','tail')):
                for q,quantity in enumerate(QUANTITIES):
                    for d,motion in enumerate(MOTIONS):
                        line=[tuple(map(Q,z[w][q][d])) for z in loads]
                        rows.append(dict(wing=wing,quantity=quantity,motion=motion,
                                         **trajectory(*line)))
            report[f'd{angle}-{axis}']=dict(grids=meshes, summary=summary(rows), observations=rows)
    print(json.dumps(dict(replay_sources_sha256=digests, grids=report),indent=2,allow_nan=False))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
