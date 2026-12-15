"""Verify grouped-age evidence and compare the independently replayed numbers."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys


HERE=Path(__file__).resolve().parent
OUTPUTS=('pilot.json','grouped-contractions.json','n128-geometry.json','n128-refinement.json')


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


def numbers(path):
    data=json.loads(path.read_bytes())
    return {key:value for key,value in data.items() if key!='elapsed_seconds'}


def compare(directory):
    for name in OUTPUTS:
        if numbers(HERE/name)!=numbers(directory/name):
            raise ValueError(f'Failed to reproduce {name}')
        print('Reproduced',name)


def main(repo,*args):
    verify(repo)
    if len(args)==1:
        compare(args[0])
    elif args:
        raise ValueError('Usage: check_replay.py REPO [OUTPUT_DIRECTORY]')
    else:
        print('Verified grouped-age sources and artifacts')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
