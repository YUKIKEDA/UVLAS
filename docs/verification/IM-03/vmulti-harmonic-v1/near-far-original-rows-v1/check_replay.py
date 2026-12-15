"""Check immutable near/far inputs and compare all row sums without timing."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys

HERE=Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repo):
    manifest=json.loads((HERE/'manifest.json').read_bytes())
    for source in manifest['sources']:
        basename=Path(source['hint']).name
        files=check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{basename}'])
        if not any(digest(repo/item.decode())==source['sha256'] for item in files.split(b'\0') if item):
            raise ValueError(f"Missing verified source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE/artifact['file'])!=artifact['sha256']:
            raise ValueError(f"Changed evidence artifact {artifact['id']}")
    print('Verified near/far source and output hashes')


def numeric(value):
    if isinstance(value,dict):
        return {key:numeric(item) for key,item in value.items()
                if not key.endswith('_seconds') and key!='peak_RSS_KiB'}
    if isinstance(value,list):
        return [numeric(item) for item in value]
    return value


def compare(folder):
    for name in ('pilot.json','eight.json','subdivision-tally.json'):
        a,b=(numeric(json.loads((path/name).read_bytes())) for path in (HERE,folder))
        if a!=b:
            raise ValueError(f'Near/far numerical evidence did not reproduce: {name}')
        print('Reproduced',name)


if __name__=='__main__':
    mode,arg=sys.argv[1:]
    if mode=='verify':
        verify(Path(arg))
    elif mode=='compare':
        compare(Path(arg))
    else:
        raise ValueError('Usage: check_replay.py verify REPO | compare DIRECTORY')
