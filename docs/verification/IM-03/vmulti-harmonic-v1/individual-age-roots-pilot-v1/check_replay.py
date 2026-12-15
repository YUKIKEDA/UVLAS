"""Check immutable inputs and the independently replayed root bounds."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys

HERE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repo):
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    for source in manifest['sources']:
        name = Path(source['hint']).name
        paths = check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{name}'])
        if not any(digest(repo/p.decode())==source['sha256'] for p in paths.split(b'\0') if p):
            raise ValueError(f"Missing verified source {source['id']}")
    for item in manifest['artifacts']:
        if digest(HERE/item['file'])!=item['sha256']:
            raise ValueError(f"Changed evidence artifact {item['id']}")
    print('Verified individual-root sources and artifacts')


def values(path):
    return {key:value for key,value in json.loads(path.read_bytes()).items()
            if not key.endswith('_seconds')}


def main(mode,*args):
    if mode=='verify' and len(args)==1:
        verify(Path(args[0]))
    elif mode=='compare' and len(args)==2:
        old,new=map(Path,args)
        if values(old)!=values(new):
            raise ValueError('Individual root proof did not reproduce')
        print('All individual-root numerical bounds reproduced')
    else:
        raise ValueError('Usage: check_replay.py verify REPO | compare ORIGINAL REPLAY')


if __name__=='__main__':
    main(*sys.argv[1:])
