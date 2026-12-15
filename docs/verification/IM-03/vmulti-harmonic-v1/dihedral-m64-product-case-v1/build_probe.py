from pathlib import Path
import json
import shlex
import subprocess
import sys
build,out=map(Path,sys.argv[1:])
entries=json.loads((build/"compile_commands.json").read_bytes())
item=next(e for e in entries if e["file"].endswith("/case_wing_geometry_test.cpp"))
source=Path(item["file"])
expected = "df8ec5a09c347a5eb41dd028bb0716e9eacc0e7c"
head = subprocess.check_output(["git", "-C", str(source.parent), "rev-parse", "HEAD"],
                               text=True).strip()
if head != expected:
    raise ValueError("Probe requires the audited product preflight call order")
flags=shlex.split(item["command"])
obj=flags[flags.index("-o")+1]
flags[flags.index("-o")+1]=str(out/"product_preflight.o")
flags[flags.index("-c")+1]=str(Path(__file__).with_name("product_preflight.cpp"))
flags += ["-I",str(source.parent)]
subprocess.run(flags,cwd=item["directory"],check=True)
commands=subprocess.check_output(["ninja","-t","commands","uvlas_test_coupling_case_wing_geometry"],cwd=build,text=True)
link=commands.splitlines()[-1].split(" && ")[1]
link=shlex.split(link)
link[link.index(obj)]=str(out/"product_preflight.o")
link[link.index("-o")+1]=str(out/"product_preflight")
subprocess.run(link,cwd=build,check=True)
