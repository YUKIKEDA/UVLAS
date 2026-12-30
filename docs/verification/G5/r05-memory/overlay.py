"""Create private GCC 14 probe headers and CMake source substitutions for R-05."""

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[3] / "core"


def substitute(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"unexpected source version for {old}")
    return text.replace(old, new)


def generate(lib, out):
    out.mkdir()
    (out / "bits").mkdir()
    (out / "structure").mkdir()
    vector = (lib / "bits/stl_vector.h").read_text()
    old = "return __n != 0 ? _Tr::allocate(_M_impl, __n) : pointer();"
    vector = substitute(
        vector,
        old,
        """auto __result = __n != 0 ? _Tr::allocate(_M_impl, __n) : pointer();
        if (!__builtin_is_constant_evaluated() && __n)
            ::r05::vector_bytes(__n * sizeof(_Tp));
        return __result;""",
    )
    (out / "bits/stl_vector.h").write_text("#pragma GCC system_header\n" + vector)
    work = (CORE / "structure/pg_trace_detail.hpp").read_text()
    work = substitute(work, "Size actions{}, bytes{};", "Size actions{}, bytes{}, external{};")
    work = substitute(
        work,
        "bytes += n * sizeof(T);",
        """bytes += n * sizeof(T);
        ::r05::forecast(external, bytes, "", 0);""",
    )
    (out / "structure/pg_trace_detail.hpp").write_text(work)
    chart = (CORE / "structure/pg_chart_detail.hpp").read_text()
    chart = substitute(
        chart,
        "Size rationals = 0)",
        """Size rationals = 0,
        const char* file = __builtin_FILE(), int line = __builtin_LINE())""",
    )
    old = "work.reserve<unsigned char>(words * n * rationals * 64);"
    chart = substitute(
        chart,
        old,
        old
        + """
    work.external += words * n * rationals * 64;
    ::r05::term(n * rationals, words * 64, file, line);
    const auto before = ::r05::meter.external;
    ::r05::forecast(work.external, work.bytes, file, line);
    if (before <= 67108864 && work.external > 67108864)
        ::r05::record("over");""",
    )
    (out / "structure/pg_chart_detail.hpp").write_text(f'#include "{HERE}/terms.hpp"\n' + chart)
    for stem, count in [("schema", 1), ("document", 2), ("si_map", 5)]:
        source = (CORE / "io" / f"{stem}.cpp").read_text()
        source, n = re.subn(r"numeric::owned_array<(\w+)>", r"::r05::owned<\1>", source)
        if n != count:
            raise ValueError(stem)
        if stem == "document":
            source = substitute(
                source,
                "if (!parse(type))",
                """const bool running = ::r05::meter.enabled;
        ::r05::meter.enabled = false;
        const bool parsed = parse(type);
        ::r05::meter.enabled = running;
        if (!parsed)""",
            )
            old = "if (plan->forecast > limits_.parser_bytes"
            source = substitute(
                source,
                old,
                "::r05::forecast(plan->forecast, plan->forecast, __FILE__, __LINE__); "
                '::r05::record("parser"); ' + old,
            )
        (out / f"{stem}.cpp").write_text(f'#include "{HERE}/owned.hpp"\n' + source)
    prep = (CORE / "io/prepare_static_plate.cpp").read_text()
    for old, label in [
        ("auto rank = [&]", "plate"),
        ("return take(PgRank::make", "dictionary"),
        ("auto partition = take", "rank"),
        ("auto transform = [&]", "partition"),
        ("return take(\n            std::move(gram)", "gram"),
        ("auto chain = root(", "transform"),
        ("auto equations = take(", "support"),
        ("auto chart = take(", "constraints"),
        ("auto state = seed(", "chart"),
    ]:
        prep = substitute(prep, old, f'::r05::record("{label}"); ' + old)
    (out / "prepare_static_plate.cpp").write_text(prep)
    app = (CORE / "app/prepare.cpp").read_text()
    app = substitute(
        app,
        "return run_static(*source, si, seconds, intervals, stop);",
        '::r05::record("read"); return run_static(*source, si, seconds, intervals, stop);',
    )
    start = app.rindex("auto source = load_case(path, stop);")
    app = app[:start] + "::r05::Run measure; " + app[start:]
    app = substitute(
        app,
        "const auto run = io::run_traction_plate(",
        '::r05::record("prepare"); const auto run = io::run_traction_plate(',
    )
    app = substitute(app, "if (!run)", '::r05::record("solve"); if (!run)')
    app = substitute(
        app,
        "include_input(limbs, checked);",
        "include_input(limbs, checked); ::r05::Snapshot snapshot{limbs, limbs.held(), arrays};",
    )
    (out / "prepare.cpp").write_text(f'#include "{HERE}/limbs.hpp"\n' + app)
    eq = (CORE / "structure/pg_equilibrium.cpp").read_text()
    for old, label in [
        ("auto budget = run->budget.begin_iteration(stop);", "begin"),
        ("const auto solved = unwrap(plate_correction(", "assembled"),
        ("state->accepted.push_back(std::move(next.step));", "accepted"),
    ]:
        eq = substitute(eq, old, f'::r05::record("{label}"); ' + old)
    (out / "pg_equilibrium.cpp").write_text(eq)
    llt = (CORE / "structure/pg_static_llt.cpp").read_text()
    old = "work.reserve<unsigned char>(terms * width);"
    llt = substitute(
        llt,
        old,
        old
        + """
    ::r05::forecast(12 * limb * n + terms * 2 * 4 * 64, work.bytes, __FILE__, __LINE__);
    ::r05::record("llt");""",
    )
    (out / "pg_static_llt.cpp").write_text(llt)
    (out / "probe.cmake").write_text(f"""
function(r05_probe)
    set(base "{out}")
    get_property(src TARGET uvlas_operators PROPERTY SOURCES)
    list(REMOVE_ITEM src io/prepare_static_plate.cpp
        io/schema.cpp io/document.cpp io/si_map.cpp app/prepare.cpp
        structure/pg_equilibrium.cpp structure/pg_static_llt.cpp)
    set_property(TARGET uvlas_operators PROPERTY SOURCES "${{src}}")
    target_sources(uvlas_operators PRIVATE
        "${{base}}/prepare.cpp" "${{base}}/prepare_static_plate.cpp"
        "${{base}}/schema.cpp" "${{base}}/document.cpp" "${{base}}/si_map.cpp"
        "${{base}}/pg_equilibrium.cpp" "${{base}}/pg_static_llt.cpp")
    target_include_directories(uvlas_operators BEFORE PUBLIC "${{base}}")
    target_compile_options(uvlas_operators PUBLIC -include "{HERE}/probe.hpp")
endfunction()
cmake_language(DEFER CALL r05_probe)
""")


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]).resolve())
