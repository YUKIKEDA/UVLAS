"""Check immutable inputs and replay results for the shared-edge experiment."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys


HERE = Path(__file__).resolve().parent
OUTPUTS = ('pilot.json','probe.json','counts.json')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repo):
    manifest = json.loads((HERE / 'manifest.json').read_bytes())
    for source in manifest['sources']:
        name = Path(source['hint']).name
        paths = check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{name}'])
        if not any(digest(repo / item.decode())==source['sha256'] for item in paths.split(b'\0') if item):
            raise ValueError(f"Missing evidence source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE / artifact['file']) != artifact['sha256']:
            raise ValueError(f"Changed evidence artifact {artifact['id']}")


def without_timing(blob):
    return {key:value for key,value in json.loads(blob).items() if not key.endswith('_seconds')}


def compare(directory):
    for name in OUTPUTS:
        expected=(HERE / name).read_bytes()
        result=(directory / name).read_bytes()
        if name == 'pilot.json':
            agrees=without_timing(expected)==without_timing(result)
        else:
            agrees=expected==result
        if not agrees:
            raise ValueError(f'Shared-edge numerical evidence did not reproduce: {name}')
        print('Reproduced', name)


def main(repo, *outputs):
    verify(repo)
    if len(outputs)==1:
        compare(outputs[0])
    elif outputs:
        raise ValueError('Usage: check_replay.py REPO [OUTPUT_DIRECTORY]')
    else:
        print('Verified shared-edge sources and artifacts')


if __name__ == '__main__':
    main(*map(Path,sys.argv[1:]))
