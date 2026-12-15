"""Check the pilot's immutable inputs and independently regenerated results."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys

HERE = Path(__file__).resolve().parent
REPLAYS = {'pilot.json': ('integrated_seconds',), 'symmetry.json': ('allocation_sample',),
           'probe.json': (), 'target-budgets.json': ()}


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify_manifest(repo):
    manifest = load(HERE / 'manifest.json')
    for source in manifest['sources']:
        name=Path(source['hint']).name
        files=check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{name}'])
        if not any(digest(repo / item.decode())==source['sha256'] for item in files.split(b'\0') if item):
            raise ValueError(f"Missing verified source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE / artifact['file']) != artifact['sha256']:
            raise ValueError(f"Changed artifact {artifact['id']}")


def main(repo, folder):
    verify_manifest(repo)
    for file, excluded in REPLAYS.items():
        recorded, new=(load(path / file) for path in (HERE,folder))
        for key in excluded:
            recorded.pop(key)
            new.pop(key,None)
        if recorded != new:
            raise ValueError(f'Replay did not reproduce {file}')
    print('Verified all continuous-age pilot sources and independently reproduced observations')


if __name__ == '__main__':
    main(*map(Path,sys.argv[1:]))
