"""Read a four-corner finite rectangle and compute the signed mixed increment."""
import argparse
import hashlib
import json
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path

ROOT = Path('docs/verification/IM-03/vmulti-harmonic-v1')
MANIFESTS={
    'grid-axes-v1':'a3edb98b7ecf076b5032f1bcf0e8196e616d74465f9757d23bdc399aab3ca343',
    'horizontal-chord-extension-v1':'02cc5ffd1458ed95f2209689ba25192f1eda1901a376f84645e0eba071333828',
    'horizontal-span-extension-v1':'e2db79e279802480a1b86ac5a105d0ff478bb7e9c75d572cc78aee9910430423',
}


def read(path, expected=None):
    raw=path.read_bytes()
    h=hashlib.sha256(raw).hexdigest()
    if expected is not None and h!=expected:
        raise ValueError(f'Unexpected hash: {path.name}')
    return json.loads(raw),h


def recorded(root, name, mesh):
    folder=ROOT/name
    manifest,_=read(root/folder/'manifest.json',MANIFESTS[name])
    m,n=mesh
    path=folder/f'd0-m{m}-n{n}.json'
    return read(root/path,manifest['artifacts'][str(path)])


def mixed(source, keys):
    records,hashes=zip(*source,strict=True)
    props=('core_radius_m','flows_mps','omega_rad_s','moment_origin_m','wake_length_m',
           'reference_sha256','frozen_observations_sha256','motions','quantities')
    for row,key in zip(records,keys,strict=True):
        if tuple(row['case'])!=(0,*key) or any(row[k]!=records[0][k] for k in props):
            raise ValueError('Different conditions at a rectangle corner')
    result=[]
    for w,wing in enumerate(('main','tail')):
        for field,quantity in enumerate(records[0]['quantities']):
            for d,motion in enumerate(records[0]['motions']):
                q0,qc,qs,qj=[tuple(map(Q,r['loads'][w][field][d])) for r in records]
                mixed_re,mixed_im=(d-c-b+a for a,b,c,d in zip(q0,qc,qs,qj,strict=True))
                den=qj[0]**2+qj[1]**2
                if den<=0:
                    raise ValueError('Need a positive fine-grid magnitude')
                exact=(mixed_re**2+mixed_im**2)/den
                result.append(dict(wing=wing,quantity=quantity,motion=motion,
                    mixed_relative_squared=str(exact),
                    mixed_relative=sqrt(float(exact))))
    return dict(corners=keys,sha256=hashes,mixed_relative_max=max(r['mixed_relative'] for r in result),
                observations=result)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('joint',type=Path,nargs='?')
    args=parser.parse_args()
    if args.joint is None:
        keys=((8,32),(16,32),(8,64),(16,64))
        corners=[recorded(args.root,'grid-axes-v1',k) for k in keys]
        report=mixed(corners,keys)
        folder=ROOT/'grid-axes-v1'
        manifest,_=read(args.root/folder/'manifest.json',MANIFESTS['grid-axes-v1'])
        path=folder/'axis-deltas-with-joint.json'
        former,_=read(args.root/path,manifest['artifacts'][str(path)])
        if abs(report['mixed_relative_max']-former['maximums']['mixed_relative'])>1e-14:
            raise ValueError('Did not reproduce the known rectangle')
    else:
        keys=((16,64),(32,64),(16,128),(32,128))
        corners=[recorded(args.root,name,k) for name,k in zip(MANIFESTS,keys[:3],strict=True)]
        corners.append(read(args.joint))
        report=mixed(corners,keys)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
