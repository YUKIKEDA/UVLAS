#!/usr/bin/env python3
"""Exercise the existing independent solver with the preselected 5-degree grids."""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import numpy as np

from compare_axes import source_file

GRIDS = ((2, 8), (4, 16), (8, 16), (4, 32))


def run(repo, m, n, output):
    if (m,n) not in GRIDS:
        raise ValueError('Grid is outside the predefined dihedral checks')
    if output.exists():
        raise FileExistsError(output)
    driver = source_file(repo, 'vmulti-grid-refinement-driver')
    source_file(repo, 'vmulti-harmonic-finite-core-v1-independent-generator')
    source_file(repo, 'uvlas.vmulti-harmonic-ideal-observations/1')
    spec = spec_from_file_location('grid_refinement', driver)
    if spec is None or spec.loader is None:
        raise RuntimeError('Cannot load the independent grid driver')
    runner = module_from_spec(spec)
    spec.loader.exec_module(runner)
    ref,frozen = runner.load_inputs(repo)
    data = runner.solve_grid(ref,frozen,5,m,n)
    matching = [row for row in frozen['records'] if row['case']==[5,m,n]]
    if matching:
        if len(matching) != 1:
            raise ValueError('Frozen observation owner is ambiguous')
        pair = np.array(matching[0]['loads']); expected=pair[...,0]+1j*pair[...,1]
        pair = np.array(data['loads']); computed=pair[...,0]+1j*pair[...,1]
        relative = float(np.max(np.abs(computed-expected)/np.abs(expected)))
        if relative >= runner.CAP:
            raise ValueError(f'Frozen reproduction misses its original tolerance: {relative}')
        data['checks']['frozen_archive_sha256']=matching[0]['source_sha256']
        data['checks']['frozen_max_observation_relative']=relative
    with output.open('x',encoding='utf-8',newline='\n') as stream:
        json.dump(data,stream,indent=2,allow_nan=False)
        stream.write('\n')
    print(json.dumps(data['checks'],allow_nan=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('m',type=int)
    p.add_argument('n',type=int)
    args=p.parse_args()
    run(args.root,args.m,args.n,args.output)
