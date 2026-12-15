"""Read pinned V-MULTI inputs or prepare the isolated full-run drivers."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys


HERE = Path(__file__).resolve().parent


def load_manifest():
    return json.loads((HERE / 'manifest.json').read_bytes())


def source_bytes(repo, source):
    name = Path(source['hint']).name
    files = check_output(
        ['git', '-C', str(repo), 'ls-files', '-z', f':(glob)**/{name}']
    ).decode().split('\0')
    for file in filter(None, files):
        data = (repo / file).read_bytes()
        if sha256(data).hexdigest() == source['sha256']:
            return data
    raise ValueError(f"Missing pinned source {source['id']}")


def sources_by_id(manifest):
    sources = manifest['sources']
    indexed = {item['id']: item for item in sources}
    if len(indexed) != len(sources):
        raise ValueError('Duplicate source identifier')
    return indexed


def verify(repo, manifest):
    for source in sources_by_id(manifest).values():
        source_bytes(repo, source)
    for artifact in manifest['artifacts']:
        data = (HERE / artifact['file']).read_bytes()
        if sha256(data).hexdigest() != artifact['sha256']:
            raise ValueError(f"Changed evidence artifact: {artifact['id']}")


def prepare(repo, manifest, out):
    sources = sources_by_id(manifest)
    drivers = {}
    for driver in manifest['drivers']:
        data = source_bytes(repo, sources[driver['source_id']])
        if 'grid_tokens' in driver:
            original,target = (s.encode() for s in driver['grid_tokens'])
            if data.count(original) != driver['token_count']:
                raise ValueError('Unexpected number of prepared grid references')
            data = data.replace(original,target)
        if sha256(data).hexdigest() != driver['sha256']:
            raise ValueError(f"Unexpected prepared driver hash: {driver['file']}")
        drivers[driver['file']] = data
    out.mkdir(exist_ok=False)
    for name, data in drivers.items():
        (out / name).write_bytes(data)


def main():
    mode, root, *rest = sys.argv[1:]
    repo = Path(root)
    manifest = load_manifest()
    if mode == 'check' and not rest:
        verify(repo, manifest)
        print(f"Verified all sources and artifacts for {manifest['id']}")
    elif mode == 'prepare' and len(rest) == 1:
        prepare(repo, manifest, Path(rest[0]))
    else:
        raise ValueError('Usage: evidence.py check REPO | prepare REPO DESTINATION')


if __name__ == '__main__':
    main()
