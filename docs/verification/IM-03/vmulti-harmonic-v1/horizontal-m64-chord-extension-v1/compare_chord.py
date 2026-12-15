"""Check full-run accounting and compare the three saved N128 fine-grid levels."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

from types import ModuleType

from evidence import load_manifest, source_bytes, sources_by_id


def load_qualification(repo, source):
    module = ModuleType('qualification')
    code = compile(source_bytes(repo, source), source['id'], 'exec')
    exec(code, module.__dict__)
    module.verify_pi()
    return module


def validate(result, execution):
    rows = 16_384
    checks = result['checks']
    if (result['schema'] != 'uvlas.vmulti-grid-continuation/1'
        or result['case'] != [0,64,128] or checks['rows'] != rows
        or checks['axis_batches'] != rows//64):
        raise ValueError('Incorrect case or all-row extent')
    readers = result['horizontal_reduction_direct_sample']
    selection = [0,127,8191,8192,16255,16383]
    if len(readers) != 2 or any(
        row['gauss_order'] != order or row['receiver_indices'] != selection
        or not 0 <= row['direct_row_relative'] < 1e-9
        for row, order in zip(readers, (24,48), strict=True)
    ):
        raise ValueError('Missing independent closed-ring rows')
    for name in ('original_residual_gauss24', 'original_residual_gauss48',
                 'cross_rule_residual_gauss24_on_gauss48'):
        items = checks[name]
        if len(items) != 4 or any(not 0 <= v < 1e-11 for v in items):
            raise ValueError(f'Missing or large all-row residue: {name}')
    for name in ('rule_max_coefficient_row_relative', 'rule_max_gamma_by_rhs_relative',
                 'rule_max_observation_relative'):
        if not 0 <= checks[name] < 1e-9:
            raise ValueError(f'Large quadrature rule difference: {name}')
    file_bytes = execution['original_matrix_file_bytes']
    if (execution['schema'] != 'uvlas.vmulti-file-backed-execution/1'
        or execution['exit_status'] != 0 or len(file_bytes) != 2
        or any(not rows*rows*16 < size < rows*rows*16+8192 for size in file_bytes)):
        raise ValueError('Incorrect full-run accounting')
    stages = execution['progress']
    rule_names = ['gauss-24.npy', 'gauss-48.npy']
    actual_solves = [(e['stage'],e['rule']) for e in stages if e['stage'].startswith('solve_')]
    expected_solves = [(stage, rule) for rule in rule_names for stage in ('solve_begin','solve_end')]
    if actual_solves != expected_solves:
        raise ValueError('Missing successful sequential solves')
    expected_batches = [(stream,complete) for stream in range(1,6)
                        for complete in range(8,rows//64+1,8)]
    batch_stages = [record for record in stages if record['stage'] == 'row_batches']
    if ([(r['stream'], r['complete']) for r in batch_stages] != expected_batches
        or any(r['total'] != rows//64 for r in batch_stages)):
        raise ValueError('Missing assembly, coefficient or all-row check batches')


def certified_per_load_phase_uncertainty(older_increment_hi, newer_increment_lo):
    # If all three phase errors are <= epsilon, each pairwise angle moves <= 2 epsilon.
    # Return the largest microdegree budget certified by the stored angle intervals.
    threshold = Q(3, 5)
    negative, positive = 0, 300_001
    while positive - negative > 1:
        trial = (negative + positive)//2
        error = Q(trial, 10**6)
        older = older_increment_hi + 2*error
        newer = newer_increment_lo - 2*error
        if newer > threshold*older/(threshold+older):
            negative = trial
        else:
            positive = trial
    return negative


def compare(qualification, coarse, center, fine):
    if (coarse['case'],center['case'],fine['case']) != ([0,16,128],[0,32,128],[0,64,128]):
        raise ValueError('Wrong grids for fixed N128 comparison')
    props = ('core_radius_m','flows_mps','omega_rad_s','moment_origin_m','wake_length_m',
             'reference_sha256','frozen_observations_sha256','motions','quantities')
    if any(c[key] != center[key] for c in (coarse, fine) for key in props):
        raise ValueError('Wrong physical comparison')
    phases = []
    fraction = Q(3,5)
    for w, wing in enumerate(('main','tail')):
        for j, quantity in enumerate(center['quantities']):
            for d, motion in enumerate(center['motions']):
                a,b,c = (tuple(map(Q, record['loads'][w][j][d])) for record in (coarse,center,fine))
                d0_lo,d0_hi = qualification.phase_degree_bounds(a,b)
                d1_lo,d1_hi = qualification.phase_degree_bounds(b,c)
                cut_lo = fraction*d0_lo/(fraction+d0_lo)
                cut_hi = fraction*d0_hi/(fraction+d0_hi)
                relative = qualification.norm2(qualification.vector((1,c),(-1,b)))/qualification.norm2(c)
                amp_c,amp_f = (qualification.sqrt_bounds(qualification.norm2(v)) for v in (b,c))
                amp_relative_lo = max(amp_c[0]-amp_f[1],amp_f[0]-amp_c[1],Q(0))/amp_f[1]
                amp_relative_hi = max(amp_c[1]-amp_f[0],amp_f[1]-amp_c[0])/amp_f[0]
                phase_rejection = ('above' if d1_lo>cut_hi else 'below' if d1_hi<cut_lo else 'overlap')
                phases.append(dict(wing=wing, quantity=quantity, drive=motion,
                                   phase_previous_deg=[float(d0_lo),float(d0_hi)],
                                   phase_next_deg=[float(d1_lo),float(d1_hi)],
                                   phase_threshold_deg=[float(cut_lo),float(cut_hi)],
                                   exact_phase_intervals_deg={
                                       'previous':[str(d0_lo),str(d0_hi)],
                                       'next':[str(d1_lo),str(d1_hi)],
                                       'threshold':[str(cut_lo),str(cut_hi)],
                                   },
                                   finite_phase_first_increment_test=phase_rejection,
                                   phase_uncertainty_supported_per_load_microdeg=(
                                       certified_per_load_phase_uncertainty(d0_hi,d1_lo)
                                       if phase_rejection == 'above' else None
                                   ),
                                   amplitude_relative=[float(amp_relative_lo),float(amp_relative_hi)],
                                   complex_relative_squared=str(relative)))
    return phases


def main():
    repo, run = map(Path,sys.argv[1:])
    sources = sources_by_id(load_manifest())
    qualification = load_qualification(repo, sources['vmulti-horizontal-m32-qualification-driver'])
    coarse, center = (json.loads(source_bytes(repo, sources[key])) for key in (
        'vmulti-horizontal-ideal-m16-n128', 'vmulti-horizontal-ideal-m32-n128'
    ))
    names = ['d0-m64-n128.json','execution.json']
    data = [(run/name).read_bytes() for name in names]
    result, execution = map(json.loads,data)
    validate(result, execution)
    print(json.dumps(dict(
        scope='Finite saved grids only; excludes unknown quadrature and solution forward errors.',
        sha256={name:sha256(raw).hexdigest() for name,raw in zip(names,data,strict=True)},
        observations=compare(qualification,coarse,center,result)),indent=2,allow_nan=False))


if __name__ == '__main__':
    main()
