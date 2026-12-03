"""Read planned bytes and observed RSS without conflating their scopes."""
from pathlib import Path
from hashlib import sha256
import json
import re
import sys


def time_record(path):
    raw = path.read_text()
    wall = re.search(r"Elapsed \(wall clock\) time .*?: ([0-9:.]+)$", raw, re.M)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", raw)
    status = re.search(r"Exit status: (\d+)", raw)
    if not wall or not rss or not status:
        raise ValueError(f"Incomplete GNU time record {path}")
    return {"wall":wall[1],"peak_rss_kib":int(rss[1]),"exit_status":int(status[1])}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def stage_log(path):
    report=[]
    for match in re.finditer(r"stage=(\S+) seconds=([.\d]+) cumulative_bytes=(\d+) work=(\d+)",path.read_text()):
        report.append(dict(stage=match[1],seconds=float(match[2]),cumulative_plan_bytes=int(match[3]),
                           internal_work=int(match[4])))
    return report


s=Path(sys.argv[1])
p=s/"product-run"
o=s/"oracle-run"
final=[
    ("representative_probe",s/"probe-time.log",s/"probe.log"),
    ("product",p/"time.log",p/"progress.log"),
    ("independent_positive_archive",o/"archive-time.log",o/"archive-progress.log"),
    ("independent_positive_continuous_operator",o/"proof-time.log",o/"proof-progress.log"),
    ("independent_ideal_observations",o/"ideal-time.log",o/"ideal-observations.log"),
    ("independent_positive_observations",o/"early-even-inverse-time.log",o/"early-even-inverse.log"),
]
result={name:time_record(t)|{"log_sha256":digest(log)} for name,t,log in final}
for name,_,log in final[:2]:
    result[name]["stages"]=stage_log(log)
print(json.dumps(result,indent=2))
