"""Check the next chord step and conditional spatial-tail bounds at fixed N64."""
from fractions import Fraction as Q
from hashlib import sha256
import importlib.util
import json
from math import atan2, degrees, log, log1p, sqrt
from pathlib import Path
import sys

BASE = Path('docs/verification/IM-03/vmulti-harmonic-v1')
DRIVER_HASH = 'f845030bcd12a837b764b1af6c20fea4db7a301f26ac9c5f77b2b7d44cf4ea93'
AMPLITUDE = Q(1,100)
PHASE = Q(1,300)  # In units of pi radians.


def load_driver(repo):
    path = repo/BASE/'dihedral-axis-extension-v1/axis_extension.py'
    if sha256(path.read_bytes()).hexdigest() != DRIVER_HASH:
        raise ValueError('Independent comparison driver differs')
    spec = importlib.util.spec_from_file_location('observations', path)
    if spec is None or spec.loader is None:
        raise RuntimeError('Cannot load comparison driver')
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    result.verify_pi_bracket()
    return result


def radius_excludes(driver, candidate, centre, radius):
    # Possible reference magnitudes, relative to the frozen centre, lie in
    # [1-radius, 1+radius]. Phase variation is no more than asin(radius).
    a = driver.norm2(candidate)
    b = driver.norm2(centre)
    amplitude = (a > b*((1+radius)*(1+AMPLITUDE))**2 or
                 a < b*((1-radius)*(1-AMPLITUDE))**2)
    theta = radius + radius**3
    if theta-theta**3/6 < radius:
        raise ValueError('Sine lower bound failed')
    phi = PHASE*driver.PI_HI + theta
    cosine_lower = 1-phi**2/2
    sine_upper = phi-phi**3/6+phi**5/120
    dot = driver.dot(candidate, centre)
    phase = dot <= 0 or abs(driver.cross(candidate,centre))*cosine_lower > dot*sine_upper
    return amplitude, phase


def verify_radius_controls(driver):
    centre = (Q(1), Q())
    respect_amplitude = (Q(99, 100), Q())
    outside_amplitude = (Q(979, 1000), Q())
    outside_phase = (Q(1), Q(1, 50))
    checks = (
        (respect_amplitude, Q(), (False, False)),
        (outside_amplitude, Q(), (True, False)),
        (outside_amplitude, Q(1, 50), (False, False)),
        (outside_phase, Q(), (False, True)),
    )
    for candidate, radius, expected in checks:
        if radius_excludes(driver, candidate, centre, radius) != expected:
            raise ValueError('Reference-radius control failed')


def find_exclusion_floor(driver, candidate, centre, metric):
    left,right = 0,50_001
    if not radius_excludes(driver,candidate,centre,Q())[metric]:
        return 0
    while right-left > 1:
        mid=(left+right)//2
        if radius_excludes(driver,candidate,centre,Q(mid,1_000_000))[metric]:
            left=mid
        else:
            right=mid
    return left


def main(repo, fine):
    driver=load_driver(repo)
    verify_radius_controls(driver)
    manifest_path=BASE/'grid-axes-v1/manifest.json'
    manifest=driver.read(repo/manifest_path,driver.INPUT_HASHES[manifest_path])
    prior = [BASE/'grid-axes-v1'/f'd0-m{m}-n64.json' for m in (8,16)]
    records=[driver.read(repo/path, manifest['artifacts'][str(path)]) for path in prior]
    raw=fine.read_bytes()
    records.append(json.loads(raw))
    metadata=('core_radius_m','flows_mps','omega_rad_s','moment_origin_m','wake_length_m',
              'reference_sha256','frozen_observations_sha256','motions','quantities')
    for m,entry in zip((8,16,32),records,strict=True):
        if entry['case'] != [0,m,64] or any(entry[k]!=records[0][k] for k in metadata):
            raise ValueError(f'Unmatched grid or physical condition: {m}')

    rows=[]
    for w,wing in enumerate(('main','tail')):
        for field,quantity in enumerate(driver.QUANTITIES):
            for drive,motion in enumerate(driver.MOTIONS):
                coarse, candidate, centre = [tuple(map(Q,r['loads'][w][field][drive])) for r in records]
                diagnostics = driver.trajectory(coarse,candidate,centre)
                e1 = driver.diff(candidate,coarse)
                e2 = driver.diff(centre,candidate)
                delta = sqrt(float(driver.norm2(e2)/driver.norm2(centre)))
                observed_q = sqrt(float(driver.norm2(e2)/driver.norm2(e1)))
                # Diagnostic requirements assuming one could prove a global
                # bound q for every future increment of this N64 sequence.
                fine_q = 1/(1+101*delta)
                prior_q = (1-100*delta)/(1+delta) if delta<=0.01 else None
                angle_step = abs(diagnostics['phase_degrees'])
                logarithmic_step = abs(log(float(driver.norm2(candidate)/driver.norm2(centre))))/2
                phase_q = 0.6/(0.6+angle_step)
                amplitude_q = log1p(0.01)/(log1p(0.01)+logarithmic_step)
                prior_angle_step = abs(degrees(atan2(float(driver.cross(coarse,candidate)),
                                                      float(driver.dot(coarse,candidate)))))
                phase_ratio = angle_step/prior_angle_step if prior_angle_step>0 else None
                rows.append(dict(
                    wing=wing, quantity=quantity, motion=motion,
                    **diagnostics,
                    current_complex_grid_step_relative=delta,
                    observed_shrink_factor=observed_q,
                    sufficient_uniform_q_ceiling_for_fine_candidate=fine_q,
                    sufficient_uniform_q_ceiling_for_prior_candidate=prior_q,
                    phase_tail_q_ceiling_for_fine_candidate=phase_q,
                    observed_phase_shrink_factor=phase_ratio,
                    log_amplitude_tail_q_ceiling_for_fine_candidate=amplitude_q,
                    observed_rate_exceeds_fine_sufficient_ceiling=observed_q>fine_q,
                    reference_radius_ppm_amplitude_needed=find_exclusion_floor(driver,candidate,centre,0),
                    reference_radius_ppm_phase_needed=find_exclusion_floor(driver,candidate,centre,1),
                ))
    high=max(row['observed_shrink_factor'] for row in rows)
    summary=driver.summary(rows)|dict(observed_shrink_factor_max=high,
        fine_sufficient_uniform_q_ceiling_min=min(row['sufficient_uniform_q_ceiling_for_fine_candidate'] for row in rows),
        observed_rates_exceed_fine_q_ceiling_count=sum(row['observed_rate_exceeds_fine_sufficient_ceiling'] for row in rows),
        fine_phase_tail_q_ceiling_min=min(row['phase_tail_q_ceiling_for_fine_candidate'] for row in rows),
        observed_phase_rates_exceed_fine_q_ceiling_count=sum(
            row['observed_phase_shrink_factor'] is not None and
            row['observed_phase_shrink_factor']>row['phase_tail_q_ceiling_for_fine_candidate']
            for row in rows),
        fine_log_amplitude_tail_q_ceiling_min=min(row['log_amplitude_tail_q_ceiling_for_fine_candidate'] for row in rows),
        prior_candidate_no_complex_disk_ceiling_count=sum(row['sufficient_uniform_q_ceiling_for_prior_candidate'] is None for row in rows),
        reference_radius_ppm_phase_needed_max=max(row['reference_radius_ppm_phase_needed'] for row in rows))
    print(json.dumps(dict(summary=summary, fine_sha256=sha256(raw).hexdigest(),
        axis='chord only with fixed N64; no uniform-tail or continuum certificate',
        old_grids={str(p):manifest['artifacts'][str(p)] for p in prior},
        observations=rows),indent=2,allow_nan=False))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
