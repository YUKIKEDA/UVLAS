"""Check frozen dependencies and compare all exact-class replay numbers."""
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
        matches=check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{basename}'])
        if not any(digest(repo/p.decode())==source['sha256'] for p in matches.split(b'\0') if p):
            raise ValueError(f"Missing verified source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE/artifact['file'])!=artifact['sha256']:
            raise ValueError(f"Changed evidence artifact {artifact['id']}")
    print('Verified mirror row evidence hashes')


def compare(paths):
    results=[{k:v for k,v in json.loads(Path(p).read_bytes()).items() if not k.endswith('_seconds')}
             for p in paths]
    if results[0]!=results[1]:
        raise ValueError('Mirror row evidence did not reproduce')
    print('Reproduced exact row classes and mirrored existing row bounds')


if __name__=='__main__':
    mode,*args=sys.argv[1:]
    if mode=='verify' and len(args)==1:
        verify(Path(args[0]))
    elif mode=='compare' and len(args)==2:
        compare(args)
    else:
        raise ValueError('Usage: check_replay.py verify REPO | compare EXPECTED ACTUAL')
