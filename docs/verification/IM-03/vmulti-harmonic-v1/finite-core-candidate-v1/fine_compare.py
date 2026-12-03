"""Compare the finest stored ideal and newly computed positive horizontal grids."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import atan2, degrees, hypot
from pathlib import Path
import sys

from candidate_gap import RADII, checked_log, verify_pi_bound
from verified_inputs import (FROZEN_HASH, GRID_MANIFEST_HASH, KEYS, check,
                             read_verified, separate_target, squared)


def compare(left, right):
    rows = []
    for w, wing in enumerate(('main','tail')):
        for g, quantity in enumerate(('Fz','My')):
            for d, drive in enumerate(KEYS):
                x,y = left[w][g][d], right[w][g][d]
                scale = hypot(*y)
                if scale <= 0:
                    raise ValueError('Missing nonzero reference observation')
                delta = squared([Q(a)-Q(b) for a,b in zip(x,y,strict=True)])
                cap = Q(1,1_000_000)
                a,b = x
                c,e = y
                rows.append(dict(wing=wing, quantity=quantity, drive=drive,
                    numerical_complex_relative=hypot(a-c,b-e)/scale,
                    numerical_amplitude_percent=100*(hypot(*x)/scale-1),
                    numerical_phase_degrees=degrees(atan2(b*c-a*e,a*c+b*e)),
                    stored_words_within_1e_6=delta <= cap**2*squared(map(Q,y))))
    return rows


def main(repo, actual_path):
    verify_pi_bound()
    archived_log = actual_path.with_name('normal-run.json')
    normal = checked_log(archived_log if archived_log.is_file()
                         else actual_path.with_name('normal.log'), RADII['normal'])
    frozen = read_verified(repo/'tests/aero/fixtures/vmulti-harmonic-ideal-v1.json',FROZEN_HASH)
    grid_dir = repo/'docs/verification/IM-03/vmulti-harmonic-v1/grid-axes-v1'
    manifest = read_verified(grid_dir/'manifest.json',GRID_MANIFEST_HASH)
    ideal_path = grid_dir/'d0-m16-n64.json'
    ideal = read_verified(ideal_path,manifest['artifacts'][str(ideal_path.relative_to(repo))])
    raw = actual_path.read_bytes()
    positive = json.loads(raw)
    if positive['case'] != ideal['case'] or positive['core_radius_m'] != 1e-5:
        raise ValueError('Not the selected positive-core grid')
    for field in ('wake_length_m','flows_mps','omega_rad_s','moment_origin_m',
                  'motions','quantities','reference_sha256','frozen_observations_sha256'):
        if positive[field] != ideal[field]:
            raise ValueError(f'Unmatched physical condition: {field}')
    p = positive['loads']
    f = next(row['loads'] for row in frozen['records'] if row['case'] == [0,8,32])
    finite_core = compare(p,ideal['loads'])
    print(json.dumps(dict(
        positive_record_sha256=sha256(raw).hexdigest(),
        core_model_fixed_fine_grid_numeric=finite_core,
        product_M8N32_vs_positive_reference_M16N64=check(
            f,p,lambda x,y:separate_target(x,y,RADII['normal'])),
        normal_product_log=normal,
    ),indent=2,allow_nan=False))


if __name__ == '__main__':
    main(*map(Path,sys.argv[1:]))
