#!/usr/bin/env python3
"""Independent blocked continuation of the frozen ideal-core two-wing problem."""
import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import numpy as np

REFERENCE_SHA = '86a5226879f6a39e93dbc285d1ece4ba80023b37ad453f120ea0061f62f6c332'
FROZEN_SHA = '847cc69595dfddd66f4acb445f74c13f1bdc8f5423ac867e18241b603b580115'
# Validate each pair of independent spatial directions at the same diagonal corner.
GRIDS = ((8, 32), (16, 32), (8, 64), (4, 32), (8, 16), (16, 64))
CAP = 1e-9
BLOCK = 64
RULES = ((24, 2), (48, 4))


def verify_file(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Frozen content mismatch: {path}')


def load_inputs(root):
    path = root / 'docs/verification/IM-03/vmulti-harmonic-v1/reference.py'
    frozen = root / 'tests/aero/fixtures/vmulti-harmonic-ideal-v1.json'
    verify_file(path, REFERENCE_SHA)
    verify_file(frozen, FROZEN_SHA)
    spec = spec_from_file_location('independent_finite_core', path)
    ref = module_from_spec(spec)
    spec.loader.exec_module(ref)
    frozen_obs = json.loads(frozen.read_bytes())
    assert frozen_obs['wake_length_m'] == ref.LENGTH and frozen_obs['omega_rad_s'] == ref.OMEGA
    assert frozen_obs['velocity_m_s'] == ref.FLOW.tolist()
    assert frozen_obs['density_kg_m3'] == ref.DENSITY
    assert frozen_obs['moment_origin_m'] == ref.ORIGIN.tolist()
    assert frozen_obs['motions'] == ref.MOTIONS and frozen_obs['quantities'] == ['Fz','My']
    return ref, frozen_obs


def observations(ref, wings, gamma):
    count = gamma.shape[0] // 2
    return np.stack([ref.loads(wing, gamma[i*count:(i+1)*count])[[2,4],:]
                     for i, wing in enumerate(wings)])


def residual(a, gamma, rhs):
    return np.linalg.norm(a @ gamma - rhs, axis=0) / np.linalg.norm(rhs, axis=0)


def relative(actual, expected, axis=None):
    return np.linalg.norm(actual-expected,axis=axis) / np.linalg.norm(expected,axis=axis)


def assemble(ref, wing_vertices, points, normals, panels, boundaries):
    count = len(points)
    span = wing_vertices[0].shape[1] - 1
    axes = [slice(count//2-span,count//2), slice(count-span,count)]
    matrices = [np.empty((count,count), dtype=complex) for _ in RULES]
    partitions = [ref.subdivide(boundaries, pieces) for _,pieces in RULES]
    # Keep each receiver's source order intact. This bounds the temporary storage
    # without changing the all-wing source set, row identity, or quadrature.
    for start in range(0, count, BLOCK):
        rows = slice(start, start+BLOCK)
        pts, ns = points[rows], normals[rows]
        base = ref.ring_projection(pts, ns, panels, 0)
        for matrix, partition, (order, _) in zip(matrices, partitions, RULES, strict=True):
            wake = ref.additive_wake(pts, ns, wing_vertices, 0, partition, order)
            matrix[rows] = base
            matrix[rows, axes[0]] += wake[:,:span]
            matrix[rows, axes[1]] += wake[:,span:]
    assert all(np.isfinite(matrix).all() for matrix in matrices)
    return matrices


def solve_grid(ref, frozen, angle, m, n):
    vertices, points, normals, rhs, panels = ref.received_context(angle,m,n)
    boundaries = ref.age_partition(points, vertices)
    coarse,fine = assemble(ref,vertices,points,normals,panels,boundaries)
    g_coarse, g_fine = (np.linalg.solve(a,rhs) for a in (coarse,fine))
    obs_coarse, obs_fine = (observations(ref,vertices,gamma) for gamma in (g_coarse,g_fine))
    report = dict(rule_max_coefficient_row_relative=float(max(relative(coarse,fine,1))),
                  rule_max_gamma_by_rhs_relative=float(max(relative(g_coarse,g_fine,0))),
                  rule_max_observation_relative=float(np.max(np.abs(obs_coarse-obs_fine)/np.abs(obs_fine))),
                  original_residual_gauss24=residual(coarse,g_coarse,rhs).tolist(),
                  original_residual_gauss48=residual(fine,g_fine,rhs).tolist(),
                  cross_rule_residual_gauss24_on_gauss48=residual(fine,g_coarse,rhs).tolist())
    if max(x for key,x in report.items() if key.startswith('rule_')) >= CAP:
        raise ValueError(f'Quadrature cross-check exceeded adopted same-grid tolerance {report}')
    if max(report['original_residual_gauss24']+report['original_residual_gauss48']) >= 1e-11:
        raise ValueError(f'Original algebraic residual exceeded limit {report}')
    key = [angle,m,n]
    if (m,n)==(8,32):
        origin = next(x for x in frozen['records'] if x['case']==key)
        words = np.array(origin['loads'])
        archived = words[...,0]+1j*words[...,1]
        freeze_error = float(np.max(np.abs(obs_fine-archived)/np.abs(archived)))
        report['frozen_archive_sha256'] = origin['source_sha256']
        report['frozen_max_observation_relative'] = freeze_error
        if freeze_error >= CAP:
            raise ValueError(f'Frozen reproduction exceeded adopted same-grid tolerance {report}')
    result = dict(schema='uvlas.vmulti-grid-continuation/1', reference_sha256=REFERENCE_SHA,
                  frozen_observations_sha256=FROZEN_SHA, case=key, core_radius_m=0,
                  wake_length_m=ref.LENGTH, flows_mps=ref.FLOW.tolist(), omega_rad_s=ref.OMEGA,
                  moment_origin_m=ref.ORIGIN.tolist(), motions=ref.MOTIONS, quantities=['Fz','My'],
                  age_base_panels=len(boundaries)-1, checks=report,
                  loads=np.stack((obs_fine.real,obs_fine.imag),axis=-1).tolist())
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--angle', type=int, choices=(0,5), default=0)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('m', type=int)
    p.add_argument('n', type=int)
    args=p.parse_args()
    if (args.m,args.n) not in GRIDS:
        p.error('Unplanned grid')
    if args.output.exists():
        raise FileExistsError(args.output)
    ref,freeze=load_inputs(args.root)
    result=solve_grid(ref,freeze,args.angle,args.m,args.n)
    with args.output.open('x', encoding='utf-8', newline='\n') as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write('\n')
    print(json.dumps(result['checks'],allow_nan=False),flush=True)


if __name__=='__main__':
    main()
