#!/usr/bin/env python3
"""Screen stored ideal-core increments and common-limit budget disk separation."""
import cmath
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

MOTIONS = ('main-heave','main-pitch','tail-heave','tail-pitch')
QUANTITIES = ('Fz','My')
PI_LOW = F('3.14159265358979323846264338327950')
PI_HIGH = F('3.14159265358979323846264338327951')


def phase_gap(high, low, times):
    """Exact stored-vector comparison with tan of the declared phase budget."""
    u,v=map(F,high)
    x,y=map(F,low)
    cross=abs(u*y-v*x)
    dot=u*x+v*y
    if dot <= 0:
        return True
    a,b = PI_LOW*times/300, PI_HIGH*times/300
    lo=(a-a**3/6)/(1-a*a/2+a**4/24)
    hi=(b-b**3/6+b**5/120)/(1-b*b/2)
    if cross > dot*hi:
        return True
    if cross < dot*lo:
        return False
    raise ValueError('The tangent enclosure must be tightened for this observation')


def amp_bounds_overlap(left,right):
    """Whether both can lie within 1% of the same positive unknown magnitude."""
    a,b=sorted(sum(F(v)**2 for v in cell) for cell in (left,right))
    if a <= 0:
        raise ValueError('Observation magnitude must be positive')
    return b <= F(101,99)**2 * a


def comparison(left,right):
    before=complex(*left)
    after=complex(*right)
    before_sq = sum(F(v)**2 for v in left)
    after_sq = sum(F(v)**2 for v in right)
    return dict(amplitude_last_pct=100*(abs(after)-abs(before))/abs(after),
                phase_last_deg=math.degrees(cmath.phase(after*before.conjugate())),
                amplitude_over_budget=not (F(99,100)**2*after_sq <= before_sq <= F(101,100)**2*after_sq),
                phase_over_budget=phase_gap(left,right,1),
                phase_disjoint=phase_gap(left,right,2),
                amplitude_disjoint=not amp_bounds_overlap(left,right))


def fields(a,b):
    rows=[]
    for w,wing in enumerate(('main','tail')):
        for q,quantity in enumerate(QUANTITIES):
            for d,drive in enumerate(MOTIONS):
                rows.append(dict(wing=wing,quantity=quantity,drive=drive,
                                 **comparison(a[w][q][d],b[w][q][d])))
    return rows


def summary(rows):
    keys=('amplitude_last_pct','phase_last_deg')
    output={key+'_max_abs': max(abs(row[key]) for row in rows) for key in keys}
    output.update((axis+'_disjoint_count',sum(r[axis+'_disjoint'] for r in rows))
                  for axis in ('amplitude','phase'))
    output['either_disjoint_count']=sum(r['amplitude_disjoint'] or r['phase_disjoint'] for r in rows)
    output['amplitude_over_1pct_count']=sum(r['amplitude_over_budget'] for r in rows)
    output['phase_over_0.6deg_count']=sum(r['phase_over_budget'] for r in rows)
    return output


def obtain(path, case, digest=None):
    raw=path.read_bytes(); actual=sha256(raw).hexdigest()
    if digest is not None and digest!=actual:
        raise ValueError(f'Saved evidence digest differs: {path.name}')
    j=json.loads(raw)
    if (j['case'] != list(case) or j['core_radius_m'] != 0 or j['wake_length_m'] != 128
            or j['motions'] != list(MOTIONS) or j['quantities'] != list(QUANTITIES)):
        raise ValueError(f'Incompatible observation record: {path.name}')
    return j['loads']


def axis_screen(base, chord, span):
    by_chord=fields(base,chord)
    by_span=fields(base,span)
    compared=list(zip(by_chord,by_span,strict=True))
    return dict(chord_summary=summary(by_chord),span_summary=summary(by_span),
                phase_chord_dominance_count=sum(abs(a['phase_last_deg'])>abs(b['phase_last_deg'])
                                                for a,b in compared),
                amplitude_span_dominance_count=sum(abs(b['amplitude_last_pct'])>abs(a['amplitude_last_pct'])
                                                   for a,b in compared),
                chord=by_chord,span=by_span)


def source_file(repo, source_id):
    manifest = json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf-8'))
    record, = (item for item in manifest['provenance']['read_only_cross_references']
               if item['id'] == source_id)
    path = repo / record['hint']
    if sha256(path.read_bytes()).hexdigest() != record['sha256']:
        raise ValueError(f'Source digest differs: {source_id}')
    return path


def comparison_inputs(repo):
    previous = source_file(repo, 'vmulti-horizontal-ideal-grid-axes-v1')
    frozen = source_file(repo, 'uvlas.vmulti-harmonic-ideal-observations/1')
    return previous.parent.relative_to(repo), json.loads(previous.read_bytes()), json.loads(frozen.read_bytes())


def main(repo, scratch):
    rel, manifest, frozen = comparison_inputs(repo)
    zero_names={key:rel/f'd0-m{key[1]}-n{key[2]}.json' for key in ((0,8,32),(0,16,32),(0,8,64),(0,16,64))}
    zero={key:obtain(repo/path,key,manifest['artifacts'][path.as_posix()]) for key,path in zero_names.items()}
    lower=next(r['loads'] for r in frozen['records'] if r['case']==[0,4,16])
    def old_run(m,n):
        hint=rel/f'd0-m{m}-n{n}.json'
        return obtain(repo/hint,(0,m,n),manifest['artifacts'][hint.as_posix()])
    report={'d0_m4_n16':axis_screen(lower,old_run(8,16),old_run(4,32))}
    baseline=zero[0,8,32]
    for axis,key in {'chord':(0,16,32),'span':(0,8,64),'joint':(0,16,64)}.items():
        rows=fields(baseline,zero[key]); report['d0_'+axis]=dict(summary=summary(rows),rows=rows)
    base, chord, span = (obtain(scratch / f'd5-m{m}-n{n}.json', (5, m, n))
                         for m, n in ((4, 16), (8, 16), (4, 32)))
    report['d5_m4_n16'] = axis_screen(base, chord, span)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))
