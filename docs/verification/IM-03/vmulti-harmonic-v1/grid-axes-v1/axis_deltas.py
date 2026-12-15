"""Compare the two coordinate refinements and their mixed difference at fixed wake."""
import cmath
from fractions import Fraction as F
from hashlib import sha256
import json
from math import degrees, log2
from pathlib import Path
import sys

AXES = {'chord': ((4,32),(8,32),(16,32)), 'span': ((8,16),(8,32),(8,64))}
MOTIONS = ['main-heave','main-pitch','tail-heave','tail-pitch']
THETA_LOW = F('3.14159265358979323846264338327950')/300
THETA_HIGH = F('3.14159265358979323846264338327951')/300
# Alternating Taylor bounds for sine/cosine, with their monotonicity here.
TAN_LOW = (THETA_LOW-THETA_LOW**3/6)/(1-THETA_LOW**2/2+THETA_LOW**4/24)
TAN_HIGH = (THETA_HIGH-THETA_HIGH**3/6+THETA_HIGH**5/120)/(1-THETA_HIGH**2/2)


def load(folder, meshes):
    result = {}
    hashes = {}
    identity = None
    for m,n in meshes:
        path = folder/f'd0-m{m}-n{n}.json'
        original=path.read_bytes()
        data=json.loads(original)
        assert data['case'] == [0,m,n] and data['core_radius_m'] == 0
        assert data['motions'] == MOTIONS and data['quantities'] == ['Fz','My']
        current=(data['omega_rad_s'],data['wake_length_m'],data['moment_origin_m'],data['flows_mps'],
                 data['frozen_observations_sha256'],data['reference_sha256'])
        if identity is not None:
            assert current == identity
        identity = current
        result[m,n]=data['loads']
        hashes[path.name]=sha256(original).hexdigest()
    return result,hashes


def delta(before,after):
    assert before and after
    return dict(complex_relative=abs(after-before)/abs(after),
                amplitude_change_pct=100*(abs(after)-abs(before))/abs(after),
                phase_change_deg=degrees(cmath.phase(after*before.conjugate())))


def budgets(before, after):
    x, y = (F(before.real), F(before.imag))
    u, v = (F(after.real), F(after.imag))
    before_sq, after_sq = x*x+y*y, u*u+v*v
    amplitude = not (F(99,100)**2*after_sq <= before_sq <= F(101,100)**2*after_sq)
    numerator, denominator = abs(x*v-y*u), x*u+y*v
    if denominator <= 0 or numerator > TAN_HIGH*denominator:
        phase = True
    elif numerator <= TAN_LOW*denominator:
        phase = False
    else:
        raise ValueError('An exact phase cutoff requires a tighter tangent bracket')
    return dict(amplitude_over_1pct=amplitude,phase_over_point6deg=phase)


def main(folder):
    cli_meshes = ((8,32),(16,32),(8,64))
    optional = ((4,32),(8,16),(16,64))
    meshes = cli_meshes+tuple((m,n) for m,n in optional if (folder/f'd0-m{m}-n{n}.json').exists())
    grids,hashes=load(folder,meshes)
    rows=[]
    for wi,wing in enumerate(('main','tail')):
        for qi,quantity in enumerate(('Fz','My')):
            for d,motion in enumerate(MOTIONS):
                def at(key):return complex(*grids[key][wi][qi][d])
                row=dict(wing=wing,quantity=quantity,motion=motion)
                for axis,(coarse,middle,fine) in AXES.items():
                    entry=delta(at(middle),at(fine))
                    entry.update(budgets(at(middle),at(fine)))
                    if coarse in grids:
                        e1,e2=at(middle)-at(coarse),at(fine)-at(middle)
                        assert e1 and e2
                        entry.update(increment_projection_cosine=(e1*e2.conjugate()).real/(abs(e1)*abs(e2)),
                                     apparent_increment_order=log2(abs(e1)/abs(e2)))
                    row[axis]=entry
                if (16,64) in grids:
                    outer=at((16,64))
                    current=at((8,32)); chord=at((16,32)); span=at((8,64))
                    mixed=(outer-span)-(chord-current)
                    row['diagonal']=delta(current,outer) | budgets(current,outer)
                    row['mixed_relative']=abs(mixed)/abs(outer)
                    row['chord_at_n64']=delta(span,outer)
                    row['span_at_m16']=delta(chord,outer)
                rows.append(row)
    maximum={}
    for axis in ('chord','span','diagonal','chord_at_n64','span_at_m16'):
        if axis in rows[0]:
            maximum[axis]={k:max(abs(r[axis][k]) for r in rows) for k in rows[0][axis]}
    for axis in ('chord','span','diagonal'):
        if axis not in maximum:
            continue
        axis_rows=[r[axis] for r in rows]
        for key in ('amplitude_over_1pct','phase_over_point6deg'):
            del maximum[axis][key]
            maximum[axis][key+'_count']=sum(r[key] for r in axis_rows)
        if 'apparent_increment_order' in axis_rows[0]:
            maximum[axis]['apparent_order_range']=[min(r['apparent_increment_order'] for r in axis_rows),
                                                    max(r['apparent_increment_order'] for r in axis_rows)]
            maximum[axis]['minimum_increment_direction_cosine']=min(r['increment_projection_cosine'] for r in axis_rows)
    if 'mixed_relative' in rows[0]:
        maximum['mixed_relative']=max(r['mixed_relative'] for r in rows)
    print(json.dumps(dict(scope='Ideal core and finite 128 m wake; observed sensitivity, no limit bound',
        provenance_sha256=hashes,maximums=maximum,observations=rows),indent=2,allow_nan=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
