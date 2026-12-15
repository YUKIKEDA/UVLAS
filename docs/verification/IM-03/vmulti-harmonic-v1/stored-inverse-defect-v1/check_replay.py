"""Check source and artifact identities, and optionally a numerical replay."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys

HERE=Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check(repo):
    manifest=json.loads((HERE/'manifest.json').read_bytes())
    for source in manifest['sources']:
        name=Path(source['hint']).name
        paths=check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{name}'])
        if not any(digest(repo/f.decode())==source['sha256'] for f in paths.split(b'\0') if f):
            raise ValueError(f"Missing verified source {source['id']}")
    for item in manifest['artifacts']:
        if digest(HERE/item['file'])!=item['sha256']:
            raise ValueError(f"Changed evidence artifact {item['id']}")
    print('Verified finite inverse sources and artifacts')


def numeric(value):
    if isinstance(value,dict):
        return {k:numeric(v) for k,v in value.items() if not k.endswith('_seconds') and k!='peak_RSS_KiB'}
    if isinstance(value,list):
        return [numeric(v) for v in value]
    return value


def compare(old,new):
    if numeric(json.loads(old.read_bytes()))!=numeric(json.loads(new.read_bytes())):
        raise ValueError('Finite inverse evidence did not reproduce')
    print('Reproduced',old.name)


if __name__=='__main__':
    mode,*paths=sys.argv[1:]
    if mode=='verify' and len(paths)==1:
        check(Path(paths[0]))
    elif mode=='compare' and len(paths)==2:
        compare(*map(Path,paths))
    else:
        raise ValueError('Usage: check_replay.py verify REPO | compare ARCHIVE REPLAY')
