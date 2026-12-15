"""Extract a compact execution record without archiving the original matrices."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys


def read_field(text, pattern):
    found=re.search(pattern,text,re.MULTILINE)
    if found is None:
        raise ValueError(f'Missing execution field: {pattern}')
    return found.group(1)


def main(folder):
    names=('start-resources.txt','resources.txt','progress.jsonl')
    originals={name:(folder/name).read_bytes() for name in names}
    start,timing,progress=(originals[name].decode('utf-8') for name in names)
    peak=int(read_field(timing,r'Maximum resident set size \(kbytes\): (\d+)'))
    swaps=int(read_field(timing,r'^\s*Swaps: (\d+)'))
    status=int(read_field(timing,r'^\s*Exit status: (\d+)'))
    elapsed=read_field(timing,r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)')
    available=int(read_field(start,r'^MemAvailable:\s+(\d+) kB'))
    source_paths=[folder/'full'/f'gauss-{rule}.npy' for rule in (24,48)]
    if status != 0:
        raise ValueError('Full run did not complete')
    record=dict(schema='uvlas.vmulti-file-backed-execution/1',
                mem_available_at_start_kib=available,peak_rss_kib_time=peak,
                swaps=swaps,exit_status=status,elapsed_wall_time=elapsed,
                original_matrix_file_bytes=[p.stat().st_size for p in source_paths],
                progress=[json.loads(line) for line in progress.splitlines()],
                raw_execution_sha256={k:sha256(v).hexdigest() for k,v in originals.items()})
    print(json.dumps(record,indent=2,allow_nan=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
