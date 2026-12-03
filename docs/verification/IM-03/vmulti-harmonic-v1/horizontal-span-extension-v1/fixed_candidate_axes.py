"""Compare the two axis steps from M16/N64 without assuming their mixed term."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import atan2, degrees, sqrt
from pathlib import Path
import sys

from axis_span import BASE, load_driver

CHORD_MANIFEST_SHA256 = '02cc5ffd1458ed95f2209689ba25192f1eda1901a376f84645e0eba071333828'


def main(repo, span_file):
    driver=load_driver(repo)
    base=BASE/'grid-axes-v1'
    chord=BASE/'horizontal-chord-extension-v1'
    b_manifest=driver.read(repo/base/'manifest.json',driver.INPUT_HASHES[base/'manifest.json'])
    c_manifest=driver.read(repo/chord/'manifest.json',CHORD_MANIFEST_SHA256)
    anchor=base/'d0-m16-n64.json'
    finer_chord=chord/'d0-m32-n64.json'
    raw=span_file.read_bytes()
    records=(driver.read(repo/anchor,b_manifest['artifacts'][str(anchor)]),
             driver.read(repo/finer_chord,c_manifest['artifacts'][str(finer_chord)]),
             json.loads(raw))
    properties=('core_radius_m','flows_mps','omega_rad_s','moment_origin_m','wake_length_m',
                'reference_sha256','frozen_observations_sha256','motions','quantities')
    for key, row in zip(((0,16,64),(0,32,64),(0,16,128)),records,strict=True):
        if tuple(row['case']) != key or any(row[k]!=records[0][k] for k in properties):
            raise ValueError('Cannot compare differing conditions')
    rows=[]
    for w,wing in enumerate(('main','tail')):
        for q,quantity in enumerate(driver.QUANTITIES):
            for d,motion in enumerate(driver.MOTIONS):
                starting,c,s=[tuple(map(Q,x['loads'][w][q][d])) for x in records]
                dc,ds=driver.diff(c,starting),driver.diff(s,starting)
                lastc,lasts=driver.dot(starting,c),driver.dot(starting,s)
                if min(lastc,lasts) <= 0:
                    raise ValueError('Unexpected phase angle outside the acute range')
                offc,offs=driver.cross(starting,c),driver.cross(starting,s)
                norm=(driver.norm2(dc),driver.norm2(ds))
                rows.append(dict(
                    wing=wing, quantity=quantity, motion=motion,
                    chord_phase_degrees=degrees(atan2(float(offc),float(lastc))),
                    span_phase_degrees=degrees(atan2(float(offs),float(lasts))),
                    chord_amplitude_percent=100*(1-sqrt(float(driver.norm2(starting)/driver.norm2(c)))),
                    span_amplitude_percent=100*(1-sqrt(float(driver.norm2(starting)/driver.norm2(s)))),
                    chord_phase_magnitude_larger=abs(offc)*lasts>abs(offs)*lastc,
                    chord_complex_difference_larger=norm[0]>norm[1],
                    signed_phase_agrees=offc*offs>0,
                    complex_increments_acute=driver.dot(dc,ds)>0,
                ))
    counts={key:sum(row[key] for row in rows) for key in (
        'chord_phase_magnitude_larger','chord_complex_difference_larger',
        'signed_phase_agrees','complex_increments_acute')}
    counts['span_amplitude_magnitude_larger']=sum(
        abs(row['span_amplitude_percent'])>abs(row['chord_amplitude_percent']) for row in rows)
    print(json.dumps(dict(
        scope='Observed separate horizontal axis steps from the same M16/N64 point. No M32/N128 mixed increment.',
        span_sha256=sha256(raw).hexdigest(), counts=counts, observations=rows,
    ),indent=2,allow_nan=False))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
