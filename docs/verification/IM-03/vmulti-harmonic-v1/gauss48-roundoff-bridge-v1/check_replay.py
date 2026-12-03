"""Verify archived bridge sources and independently regenerated observations."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys

HERE=Path(__file__).resolve().parent
OUTPUTS=('pilot.json','block.json','weighted-budget.json')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repo):
    manifest=json.loads((HERE/'manifest.json').read_bytes())
    for source in manifest['sources']:
        basename=Path(source['hint']).name
        matches=check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{basename}'])
        if not any(digest(repo/p.decode())==source['sha256'] for p in matches.split(b'\0') if p):
            raise ValueError(f"Missing verified source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE/artifact['file'])!=artifact['sha256']:
            raise ValueError(f"Changed evidence artifact {artifact['id']}")


def numeric(value):
    if isinstance(value,dict):
        return {key:numeric(item) for key,item in value.items()
                if not key.endswith('_seconds') and key not in ('peak_RSS_KiB','elapsed_seconds_after_setup')}
    if isinstance(value,list):
        return [numeric(item) for item in value]
    return value


def compare(out):
    for name in OUTPUTS:
        one,two=(numeric(json.loads((d/name).read_bytes())) for d in (HERE,out))
        if one!=two:
            raise ValueError(f'Roundoff bridge proof did not reproduce {name}')
        print('Reproduced',name)


def main(repo,*args):
    verify(repo)
    if len(args)==1:
        compare(args[0])
    elif args:
        raise ValueError('Usage: check_replay.py REPO [OUTPUT_DIRECTORY]')
    else:
        print('Verified roundoff bridge sources and artifacts')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
