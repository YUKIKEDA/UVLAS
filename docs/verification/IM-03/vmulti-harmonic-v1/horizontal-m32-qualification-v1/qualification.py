"""Per-observable fixed-grid qualification gaps; finite samples never issue a certificate."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt, sqrt
from pathlib import Path
from subprocess import check_output
import sys

PI_LO = Q('3.14159265358979323846264338327950')
PI_HI = Q('3.14159265358979323846264338327951')
PHASE_RAD_LO = PI_LO / 300
PERCENT = Q(1,100)
DISK_CEILING = Q(1,101)
GRID = ((16, 64), (32, 64), (16, 128), (32, 128), (8, 64), (16, 32))
INPUTS = {
    'd0-m16-n64.json': '10d2352283c209e42d20f0a74c9125ee1632bd2114697c70ddb1c65382deb2d4',
    'd0-m32-n64.json': '1428b07b1f2f2da25752202ac891ab3668c1395ef66118e6a656cc254fc207d9',
    'd0-m16-n128.json': '17316dd1cd770010bb54f327c4766ea07caa4aa6155122cf5228fe12dc8aaa39',
    'd0-m32-n128.json': '8026aa60fac00a1075a2095956d063e35fa81224dc5dba20c535afbfe78e464b',
    'd0-m8-n64.json': 'e214dd0299cdb49ac76d72f959fb10c828736629b560eed473a2e9da0fc46081',
    'd0-m16-n32.json': '2608af1becb233e6d47b789c0f142ebd137aa093860d320c272ef9c3bab49363',
}
EDGES = {
    'anchor':'candidate finite ideal exact to archived centre',
    'product':'candidate finite positive product to exact',
    'core':'candidate finite exact positive to ideal',
    'chord':'candidate exact ideal fixed128 pure chord tail',
    'span':'candidate exact ideal fixed128 pure span tail',
    'mixed':'candidate exact ideal fixed128 mixed tail',
    'wake':'continuum ideal128 to continuum ideal infinite',
}


def verify_pi():
    def bracket(d,n):
        total=sum((Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n)),Q())
        other=total+Q((-1)**n,(2*n+1)*d**(2*n+1))
        return min(total,other),max(total,other)
    a,b=bracket(5,28)
    c,d=bracket(239,10)
    if not PI_LO <= 16*a-4*d <= 16*b-4*c <= PI_HI:
        raise ValueError('Phase conversion bound not proved')


def recorded(repo):
    """Resolve each evidence name among tracked files, then check its pinned digest."""
    paths = check_output(
        ['git', '-C', str(repo), 'ls-files', '-z',
         *(f':(glob)**/{name}' for name in INPUTS)]
    ).decode().split('\0')
    found = {}
    for item in filter(None, paths):
        path = repo / item
        data = path.read_bytes()
        if sha256(data).hexdigest() == INPUTS[path.name]:
            found[path.name] = json.loads(data)
    if len(found) != len(INPUTS):
        raise ValueError(f'Missing pinned evidence: {sorted(INPUTS.keys() - found.keys())}')
    return [found[f'd0-m{m}-n{n}.json'] for m, n in GRID]


def norm2(z):
    return z[0]**2+z[1]**2


def vector(*signed):
    return tuple(sum((factor*z[axis] for factor,z in signed),Q()) for axis in range(2))


def sqrt_bounds(x):
    """Enclose an exact square root by rational multiples of 10^-18."""
    grid=10**18
    least=isqrt((x.numerator*grid**2)//x.denominator)
    low=Q(least,grid)
    return low,low if low**2==x else Q(least+1,grid)


def phase_degree_bounds(a,b):
    # The stored loads used here make an acute comparison with small |tan(angle)|.
    dot=a[0]*b[0]+a[1]*b[1]
    cross=abs(a[0]*b[1]-a[1]*b[0])
    if dot<=0 or cross>=dot/20:
        raise ValueError('Angle outside the small acute enclosure')
    x=cross/dot
    lower=x-x**3/3
    upper=lower+x**5/5
    unit=10**12
    lo,hi=unit*180*lower/PI_HI,unit*180*upper/PI_LO
    return Q(lo.numerator//lo.denominator,unit),Q(-((-hi.numerator)//hi.denominator),unit)


def cap_ppm(passes):
    lo,hi=0,1_000_000
    if not passes(Q(0)):
        return None
    while hi-lo>1:
        mid=(lo+hi)//2
        if passes(Q(mid,1_000_000)):
            lo=mid
        else:
            hi=mid
    return lo


def spatial(c,s,m,qc,qs,qx,qy):
    return c*qc/(1-qc)+s*qs/(1-qs)+m*qx*qy/((1-qx)*(1-qy))


def assess(entries):
    """All input widths are nonnegative fractions of the digital anchor magnitude."""
    keep={}
    for key,edge,bound in entries:
        if key not in EDGES or edge!=EDGES[key] or key in keep or bound<0:
            return {'status':'wrong or duplicated endpoint'}
        keep[key]=bound
    pending=sorted(set(EDGES)-set(keep))
    if pending:
        return {'status':'unqualified', 'missing':pending}
    b=1-keep['anchor']
    p=keep['product']+keep['core']
    r=sum((keep[k] for k in ('chord','span','mixed','wake')),Q())
    if b<=r or b<=p:
        return {'status':'unqualified: unresolved denominator'}
    x,y=p/b,r/b
    if max(x,y)>Q(1,20):
        return {'status':'sufficient disk test fails'}
    angle=0
    for a in (x,y):
        z=a+a**3
        if z-z**3/6 < a:
            raise ValueError('Sine inequality failed')
        angle+=z
    amplitude=(p+r)/(b-r)
    passed=amplitude<=PERCENT and angle<=PHASE_RAD_LO
    return {'status':'sufficient disk test passes' if passed else 'sufficient disk test fails',
            'amplitude_relative_upper':str(amplitude),
            'phase_radian_upper':str(angle)}


def run_controls():
    e=lambda k,v:(k,EDGES[k],Q(v))
    valid=[e(k,0) for k in EDGES]
    cases={}
    cases['finite_only']=assess([])
    cases['no_wake']=assess([row for row in valid if row[0]!='wake'])
    cases['reused_small_positive_wake']=assess([
        row if row[0]!='wake' else ('wake','M8/N32 positive ideal-model mismatch',Q(1,700))
        for row in valid])
    cases['duplicate_core']=assess(valid+[e('core',Q(1,1000))])
    cases['complete_small_disk']=assess([
        e(k,Q(1,1000) if k!='anchor' else Q(1,10000)) for k in EDGES])
    cases['cancellation_is_not_a_budget']=assess([
        e(k,Q(6,1000) if k in ('chord','span') else Q(0)) for k in EDGES])
    cases['uncertain_anchor_lowers_denominator']=assess([
        e(k,{'anchor':Q(1,100), 'span':DISK_CEILING}.get(k,Q(0))) for k in EDGES])
    if cases['finite_only']['status']!='unqualified' or cases['no_wake']['missing']!=['wake']:
        raise ValueError('A missing budget item was admitted')
    if any(cases[x]['status']!='wrong or duplicated endpoint'
           for x in ('reused_small_positive_wake','duplicate_core')):
        raise ValueError('An invalid budget edge was accepted')
    if cases['complete_small_disk']['status']!='sufficient disk test passes':
        raise ValueError('A complete in-budget case was rejected')
    if any(cases[x]['status']!='sufficient disk test fails'
           for x in ('cancellation_is_not_a_budget','uncertain_anchor_lowers_denominator')):
        raise ValueError('Found an unsound budget sum')
    return cases


def two_limits(values):
    """Negative control: finite data alone do not bound a bivariate limit."""
    samples = [(Q(1,m)+Q(1,3*n),value) for (m,n),value in values]
    if len({t for t,_ in samples})!=len(samples):
        raise ValueError('Witness parametrization collides')
    def polynomial(t):
        result=[Q(0),Q(0)]
        for u,value in samples:
            weight=Q(1)
            for v,_ in samples:
                if u!=v:
                    weight*=(t-v)/(u-v)
            for i in range(2):
                result[i]+=weight*value[i]
        return tuple(result)
    def reference(t, limit):
        base=polynomial(t)
        origin=polynomial(Q(0))
        factor=Q(1)
        for v,_ in samples:
            factor*=(t-v)/(-v)
        return tuple(x+factor*(target-original) for x,target,original in zip(base,limit,origin,strict=True))
    center=values[-1][1]
    outside=tuple(Q(49,50)*z for z in center)
    for limit in (center,outside):
        if reference(Q(0),limit)!=limit or any(reference(t,limit)!=v for t,v in samples):
            raise ValueError('Finite-data negative control failed')
    # Compare to the exact limiting amplitude; the outside case is 1/49 > 1%.
    return {'matched_finite_observations':len(samples),
            'compatible_limit_example_relative_error':0,
            'incompatible_limit_example_relative_error':'1/49',
            'scope':'Algebraic smooth counterexample, not a solution of the physical problem'}


def main(repo):
    verify_pi()
    *cases, old_c, old_s = recorded(repo)
    rows=[]
    props=('core_radius_m','flows_mps','omega_rad_s','moment_origin_m','wake_length_m',
           'reference_sha256','frozen_observations_sha256','motions','quantities')
    for record in (*cases,old_c,old_s):
        if any(record[k]!=cases[0][k] for k in props):
            raise ValueError('Grid physical metadata differ')
    take=lambda record,w,q,d:tuple(map(Q,record['loads'][w][q][d]))
    for w,wing in enumerate(('main','tail')):
        for q,quantity in enumerate(cases[0]['quantities']):
            for d,motion in enumerate(cases[0]['motions']):
                a,b,c,z=(take(record,w,q,d) for record in cases)
                sz=norm2(z)
                if sz<=0:
                    raise ValueError('Unqualified zero amplitude')
                chord,span,mixed=(vector((1,z),(-1,c)),
                                  vector((1,z),(-1,b)),
                                  vector((1,z),(-1,b),(-1,c),(1,a)))
                du,ds,dm=(sqrt_bounds(norm2(x)/sz)[1] for x in (chord,span,mixed))
                edge_rate=cap_ppm(lambda ratio: spatial(du,ds,dm,ratio,ratio,ratio,ratio)<=DISK_CEILING)
                chord_only=cap_ppm(lambda ratio: spatial(du,0,0,ratio,0,0,0)<=DISK_CEILING)
                span_only=cap_ppm(lambda ratio: spatial(0,ds,0,0,ratio,0,0)<=DISK_CEILING)
                old_c0,old_s0=(take(record,w,q,d) for record in (old_c,old_s))
                phase_lo,phase_hi=phase_degree_bounds(z,c)
                phase_q=Q(3,5)/(Q(3,5)+phase_hi)
                phase_check_cut=(phase_hi*Q(3,5)/(Q(3,5)+phase_hi))
                c_prior=vector((1,a),(-1,old_c0))
                s_prior=vector((1,a),(-1,old_s0))
                rows.append(dict(
                    wing=wing, quantity=quantity, drive=motion,
                    anchor_load_magnitude_lower=str(sqrt_bounds(sz)[0]),
                    chord_seed_upper_relative=str(du),span_seed_upper_relative=str(ds),
                    mixed_seed_upper_relative=str(dm),
                    optimistic_equal_uniform_q_ceiling_ppm=edge_rate,
                    archived_chord_phase_degrees_lower=str(phase_lo),
                    archived_chord_phase_degrees_upper=str(phase_hi),
                    optimistic_chord_phase_q_sufficient_ppm=(10**6*phase_q).numerator//(10**6*phase_q).denominator,
                    archive_only_first_link_phase_rejection_threshold_upper_deg=str(phase_check_cut),
                    optimistic_chord_only_q_ceiling_ppm=chord_only,
                    optimistic_span_only_q_ceiling_ppm=span_only,
                    historical_N64_chord_ratio=sqrt(float(norm2(vector((1,b),(-1,a)))/norm2(c_prior))),
                    historical_M16_span_ratio=sqrt(float(norm2(vector((1,c),(-1,a)))/norm2(s_prior))),
                    external_widths=assess([])))
    # Same actual observable on the four corners plus the two preceding axis seeds.
    negative = two_limits([
        (mesh, take(record, 1, 1, 1))
        for mesh, record in zip(GRID, (*cases, old_c, old_s), strict=True)
        if mesh != (32, 128)
    ] + [((32, 128), take(cases[-1], 1, 1, 1))])
    report=dict(scope='Conditional per-observation gap only. No product, space, core or wake upper bounds assigned.',
                uniform_disk_relative_ceiling=str(DISK_CEILING),
                input_hashes=INPUTS,
                audit_controls=run_controls(),finite_data_negative_control=negative,observations=rows)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
