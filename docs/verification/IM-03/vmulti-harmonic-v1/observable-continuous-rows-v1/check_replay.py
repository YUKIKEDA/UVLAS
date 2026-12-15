"""Check immutable sources and independently reproduced continuous-row results."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys


HERE=Path(__file__).resolve().parent
REPLAYS=('selection.json','preflight.json','rows.json','coverage.json','cost.json')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repo):
    manifest=json.loads((HERE/'manifest.json').read_bytes())
    for source in manifest['sources']:
        name=Path(source['hint']).name
        files=check_output(['git','-C',str(repo),'ls-files','-z',f':(glob)**/{name}'])
        if not any(digest(repo/item.decode())==source['sha256'] for item in files.split(b'\0') if item):
            raise ValueError(f"Missing verified source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE/artifact['file'])!=artifact['sha256']:
            raise ValueError(f"Changed evidence artifact {artifact['id']}")


def numeric(value):
    if isinstance(value,dict):
        return {key:numeric(item) for key,item in value.items()
                if key not in ('seconds','peak_rss_KiB','allowed') and not key.endswith('_seconds')}
    if isinstance(value,list):
        return [numeric(item) for item in value]
    return value


def compare(directory):
    for name in REPLAYS:
        old,new=(numeric(json.loads((p/name).read_bytes())) for p in (HERE,directory))
        if old!=new:
            raise ValueError(f'Failed to reproduce {name}')
        print('Reproduced',name)


def main(repo,*outputs):
    verify(repo)
    if len(outputs)==1:
        compare(outputs[0])
    elif outputs:
        raise ValueError('Usage: check_replay.py REPO [OUTPUT_DIRECTORY]')
    else:
        print('Verified continuous-row sources and artifacts')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
