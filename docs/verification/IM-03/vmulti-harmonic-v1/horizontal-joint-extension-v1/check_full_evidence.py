"""Check the joint output, original-row progress, and the three other saved corners."""
from fractions import Fraction as Q
import importlib.util
import json
from math import atan2, degrees, isfinite, sqrt
from pathlib import Path
import sys

import mixed_compare

BASE=Path('docs/verification/IM-03/vmulti-harmonic-v1')
AXIS_DRIVER_HASH='f845030bcd12a837b764b1af6c20fea4db7a301f26ac9c5f77b2b7d44cf4ea93'
GRIDS=((16,64),(32,64),(16,128),(32,128))


def axis_driver(repo):
    from hashlib import sha256
    path=repo/BASE/'dihedral-axis-extension-v1/axis_extension.py'
    if sha256(path.read_bytes()).hexdigest()!=AXIS_DRIVER_HASH:
        raise ValueError('Unexpected exact axis driver')
    spec=importlib.util.spec_from_file_location('comparisons',path)
    if spec is None or spec.loader is None:
        raise ValueError('No comparison loader')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.verify_pi_bracket()
    return module


def validate_run(folder, completed):
    n=8192
    checks=completed['checks']
    if checks['rows']!=n or checks['axis_batches']!=128:
        raise ValueError('Unexpected original row coverage')
    expected=[0,127,4095,4096,8063,8191]
    samples=completed['horizontal_reduction_direct_sample']
    if [r['gauss_order'] for r in samples]!=[24,48] or any(
        r['receiver_indices']!=expected or not 0 <= r['direct_row_relative'] < 1e-9 for r in samples
    ):
        raise ValueError('The two direct checks are incomplete')
    if any(not 0 <= checks[key] < 1e-9 for key in
           ('rule_max_coefficient_row_relative','rule_max_gamma_by_rhs_relative','rule_max_observation_relative')):
        raise ValueError('Cross-rule accuracy contract failed')
    for field in ('original_residual_gauss24','original_residual_gauss48'):
        if len(checks[field])!=4 or not all(0 <= v < 1e-11 for v in checks[field]):
            raise ValueError('Original nonpenetration residual failed')
    cross=checks['cross_rule_residual_gauss24_on_gauss48']
    if len(cross)!=4 or not all(isfinite(v) and v >= 0 for v in cross):
        raise ValueError('Cross-rule original residual diagnostic is incomplete')
    evidence=json.loads((folder/'execution.json').read_bytes())
    if evidence['schema']!='uvlas.vmulti-file-backed-execution/1' or evidence['exit_status']!=0:
        raise ValueError('Missing successful resource measurement')
    progress=evidence['progress']
    counters=[(e['stream'],e['complete']) for e in progress if e['stage']=='row_batches']
    expected_counters=[(stream,row) for stream in range(1,6) for row in range(8,129,8)]
    if counters!=expected_counters:
        raise ValueError('Missing full row progress for assembly and replay streams')
    events=[(e['stage'],e['rule']) for e in progress if e['stage'].startswith('solve_')]
    expected_events=[('solve_begin','gauss-24.npy'),('solve_end','gauss-24.npy'),
                     ('solve_begin','gauss-48.npy'),('solve_end','gauss-48.npy')]
    if events!=expected_events:
        raise ValueError('Expected sequential solves, one per quadrature rule')
    file_bytes=evidence['original_matrix_file_bytes']
    if len(file_bytes)!=2 or not all(n*n*16 < size < n*n*16+8192 for size in file_bytes):
        raise ValueError('Unexpected full original matrix storage')
    return dict(
        maximum_rss_kib_time=evidence['peak_rss_kib_time'],
        maximum_rss_kib_python=completed['peak_rss_KiB_linux'],
        elapsed_seconds_python=completed['elapsed_seconds'],
        measured_phase_seconds=checks['phase_times'],
        original_matrix_file_bytes=file_bytes,
        maximum_same_rule_residual=max(checks['original_residual_gauss24']+checks['original_residual_gauss48']),
        maximum_cross_rule_residual=max(cross),
        maximum_direct_row_difference=max(r['direct_row_relative'] for r in samples),
    )


def compare(driver, records):
    rows=[]
    for w,wing in enumerate(('main','tail')):
        for q,quantity in enumerate(driver.QUANTITIES):
            for d,drive in enumerate(driver.MOTIONS):
                coords=[tuple(map(Q,k['loads'][w][q][d])) for k in records]
                out=dict(wing=wing,quantity=quantity,drive=drive)
                for label,(i,j) in {
                    'joint_from_M16N64':(0,3),
                    'span_at_M32':(1,3),
                    'chord_at_N128':(2,3),
                }.items():
                    a,b=coords[i],coords[j]
                    aa,bb=driver.norm2(a),driver.norm2(b)
                    dd=driver.norm2(driver.diff(a,b))
                    if min(aa,bb)<=0:
                        raise ValueError('Need a positive scale')
                    out[label]=dict(
                        amplitude_pct=100*(1-sqrt(float(aa/bb))),
                        phase_degrees=degrees(atan2(float(driver.cross(a,b)),float(driver.dot(a,b)))),
                        complex_relative=sqrt(float(dd/bb)),
                        amplitude_exceeds_budget=not (Q(99,100)**2*bb<=aa<=Q(101,100)**2*bb),
                        phase_exceeds_budget=driver.angle_over(a,b,1),
                        common_limit_excluded=(max(aa,bb)>Q(101,99)**2*min(aa,bb) or driver.angle_over(a,b,2)),
                    )
                rows.append(out)
    return rows


def main(repo, folder):
    corners=[mixed_compare.recorded(repo,name,key) for name,key in
             zip(mixed_compare.MANIFESTS,GRIDS[:3],strict=True)]
    corners.append(mixed_compare.read(folder/'d0-m32-n128.json'))
    mixed=mixed_compare.mixed(corners,GRIDS)
    driver=axis_driver(repo)
    records=[r for r,_ in corners]
    run=validate_run(folder,records[-1])
    rows=compare(driver,records)
    max_mixed=max(mixed['observations'],key=lambda r:r['mixed_relative'])
    summaries={}
    for label in ('joint_from_M16N64','span_at_M32','chord_at_N128'):
        group=[r[label] for r in rows]
        summaries[label]=dict(
            maxima={k:max(abs(r[k]) for r in group)
                    for k in ('amplitude_pct','phase_degrees','complex_relative')},
            counts={k:sum(r[k] for r in group)
                    for k in ('amplitude_exceeds_budget','phase_exceeds_budget','common_limit_excluded')},
        )
    print(json.dumps(dict(maximum_mixed=max_mixed,run=run,comparisons=summaries,
                          observations=rows),indent=2,allow_nan=False))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
