"""Validate the preserved dual residual evidence and optional external matrix files."""
from hashlib import file_digest, sha256
import json
from pathlib import Path
from subprocess import check_output
import sys


HERE = Path(__file__).resolve().parent
OUTPUTS = ('small.json', 'm32.json', 'm64.json', 'dominance.json')


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repo, manifest):
    for source in manifest['sources']:
        name = Path(source['hint']).name
        paths = check_output(['git', '-C', str(repo), 'ls-files', '-z', f':(glob)**/{name}'])
        if not any(digest(repo / item.decode()) == source['sha256'] for item in paths.split(b'\0') if item):
            raise ValueError(f"Missing verified source {source['id']}")
    for artifact in manifest['artifacts']:
        if digest(HERE / artifact['file']) != artifact['sha256']:
            raise ValueError(f"Changed evidence {artifact['id']}")


def verify_matrices(manifest, files):
    number = len(manifest['external_matrices'])
    if len(files) != number:
        raise ValueError(f'Pass all {number} matrix files in manifest order')
    for record,path in zip(manifest['external_matrices'], files, strict=True):
        if path.stat().st_size != record['bytes']:
            raise ValueError(f"Unexpected matrix size: {record['id']}")
        with path.open('rb') as stream:
            digest = file_digest(stream,'sha256').hexdigest()
        if digest != record['sha256']:
            raise ValueError(f"Unexpected matrix digest: {record['id']}")


def without_measured_resources(value):
    if isinstance(value, dict):
        return {key: without_measured_resources(item) for key,item in value.items()
                if not key.endswith('_seconds') and key!='peak_rss_KiB'}
    if isinstance(value, list):
        return [without_measured_resources(item) for item in value]
    return value


def compare_outputs(directory, files):
    for name in files:
        if name not in OUTPUTS:
            raise ValueError(f'Unknown replay output {name}')
        expected = without_measured_resources(load(HERE / name))
        actual = without_measured_resources(load(directory / name))
        if expected != actual:
            raise ValueError(f'Failed to reproduce {name}')
        print('Reproduced', name)


def main():
    mode, root, *args = sys.argv[1:]
    manifest = load(HERE / 'manifest.json')
    verify(Path(root), manifest)
    if mode=='check' and not args:
        print('Verified all observable-dual sources and artifacts')
    elif mode=='matrices':
        verify_matrices(manifest, list(map(Path,args)))
        print('Verified both external matrix SHA-256 digests')
    elif mode=='compare' and len(args)>1:
        compare_outputs(Path(args[0]), args[1:])
    else:
        raise ValueError('Usage: check_replay.py {check|matrices|compare} REPO [FILES...]')


if __name__ == '__main__':
    main()
