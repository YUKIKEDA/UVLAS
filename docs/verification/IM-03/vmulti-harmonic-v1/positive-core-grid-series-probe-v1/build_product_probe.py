"""Patch only the frozen product test harness for the alternate chord Case."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shlex
import subprocess


def main(snapshot,out):
    build=snapshot/"release"
    source=snapshot/"source/tests/coupling/case_wing_geometry_test.cpp"
    target="uvlas_test_coupling_case_wing_geometry"
    text=source.read_text()

    def change(before,after):
        nonlocal text
        if text.count(before)!=1:
            raise ValueError(f"Unrecognized product test input: {before}")
        text=text.replace(before,after)
    change("bool decimal_wake = false) {","bool decimal_wake = false, bool leading_square = false) {")
    change("    auto source_bytes = frozen(dihedral, chord, span);",
           """    auto source_bytes = frozen(dihedral, chord, span);
    if (leading_square) {
        REQUIRE(chord == 4);
        auto alternative = tokens::parse(source_bytes);
        for (std::size_t patch = 0; patch < 4; ++patch) {
            surface(alternative, patch).set("chord", tokens::parse("[0,0.0625,0.25,0.5625,1]"));
        }
        source_bytes = alternative.wire();
    }""")
    change("    const auto ideal = ideal_harmonic_loads(selected, reference);",
           """    const auto ideal = leading_square ? ref.at("shifted_ideal_loads")
                                      : ideal_harmonic_loads(selected, reference);""")
    for d in (0,5):
        path=out/"series"/f"product-d{d}-m4-n16.json"
        text+=f'''
TEST_CASE("Leading-square positive-core V-MULTI d{d}-m4-n16",
          "[.vmulti-leading-square][V-MULTI][verification]") {{
    run_harmonic(harmonic_reference("{path}"), {{{d}, 4, 16}}, false, false,
                 HarmonicCore::Baseline, false, true);
}}
'''
    modified=out/source.name
    modified.write_text(text)
    obj=out/"case_wing_geometry_test.cpp.o"
    entry,=(r for r in json.loads((build/"compile_commands.json").read_bytes()) if Path(r["file"])==source)
    args=[str(obj) if v==entry["output"] else str(modified) if v==str(source) else v
          for v in shlex.split(entry["command"])]
    subprocess.run(args,cwd=build,check=True)
    ninja=Path("/home/raccoondog/mydata/programs/UVLAS/out/handoff-tools/ubuntu/root/usr/bin/ninja")
    command=subprocess.check_output([str(ninja),"-t","commands",target],cwd=build,text=True)
    link=command.splitlines()[-1].removeprefix(": && ").removesuffix(" && :")
    executable=out/target
    args=[str(obj) if v==entry["output"] else str(executable) if v=="tests/"+target else v
          for v in shlex.split(link)]
    if str(obj) not in args or str(executable) not in args:
        raise ValueError("Did not identify linked test object")
    subprocess.run(args,cwd=build,check=True)
    rec=dict(product_source_sha256=sha256(source.read_bytes()).hexdigest(),
             probe_source_sha256=sha256(modified.read_bytes()).hexdigest(),
             exe_sha256=sha256(executable.read_bytes()).hexdigest(),
             reference="94b3fc65 product Release snapshot, altered test only")
    print(json.dumps(rec,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    main(args.snapshot,args.out)
