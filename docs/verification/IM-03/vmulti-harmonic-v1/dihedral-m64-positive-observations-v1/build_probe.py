from pathlib import Path
import json,shlex,subprocess,sys
build,out=map(Path,sys.argv[1:3])
entries=json.loads((build/"compile_commands.json").read_bytes())
def compile(name, scratch_source, output):
    item=next(e for e in entries if e["file"].endswith("/"+name))
    source=Path(item["file"])
    flags=shlex.split(item["command"])
    obj=flags[flags.index("-o")+1]
    flags[flags.index("-o")+1]=str(out/output)
    flags[flags.index("-c")+1]=str(out/scratch_source)
    flags += ["-I",str(source.parent)]
    subprocess.run(flags,cwd=item["directory"],check=True)
    return obj
obj=compile("case_wing_geometry_test.cpp","formal_case.cpp","formal_case.o")
compile("discrete_nonpenetration.cpp","timed_discrete.cpp","timed_discrete.o")
commands=subprocess.check_output(["ninja","-t","commands","uvlas_test_coupling_case_wing_geometry"],cwd=build,text=True)
link=shlex.split(commands.splitlines()[-1].split(" && ")[1])
objects=[out/"formal_case.o",out/"timed_discrete.o"]
if len(sys.argv)==4:
    compile("dense_solve.cpp",Path(sys.argv[3]),"dense_solve.o")
    objects.append(out/"dense_solve.o")
link[link.index(obj):link.index(obj)+1]=list(map(str,objects))
link[link.index("-o")+1]=str(out/"formal_probe")
subprocess.run(link,cwd=build,check=True)
