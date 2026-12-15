from pathlib import Path
import sys
p=Path(sys.argv[1])
t=p.read_text()
t='#include <atomic>\n#include <chrono>\n#include <cstdio>\n'+t
anchor='''    static constexpr std::size_t max_contour_workers = 4;'''
assert t.count(anchor)==1
t=t.replace(anchor,anchor+'''
    using MeasureClock = std::chrono::steady_clock;
    static void stage(const char* name, MeasureClock::time_point start,
                      const core::ResourcePlan& memory, const p::Work& work) {
        std::fprintf(stderr, "stage=%s seconds=%.6f cumulative_bytes=%llu work=%llu\\n", name,
                     std::chrono::duration<double>(MeasureClock::now()-start).count(),
                     static_cast<unsigned long long>(memory.allocated_bytes()),
                     static_cast<unsigned long long>(work.used));
        std::fflush(stderr);
    }
''')
i=t.index('    static DiscreteHarmonicWakeUpdate\n    harmonic_wake')
j=t.index('    static ContourSession contour_session',i)
ch=t[i:j]
ch=ch.replace('        contour_ranges(\n            count','        std::atomic_size_t done{0};\n        const auto evaluation = MeasureClock::now();\n        contour_ranges(\n            count',1)
needle="                        coefficients.values()[b * count + i] = coefficient;\n                    }"
assert ch.count(needle)==1
ch=ch.replace(needle,needle+'''
                    const auto completed = done.fetch_add(1, std::memory_order_relaxed) + 1;
                    if (completed % 512 == 0) {
                        std::fprintf(stderr, "wake_rows=%zu/%zu seconds=%.3f\\n", completed,
                            count, std::chrono::duration<double>(MeasureClock::now()-evaluation).count());
                        std::fflush(stderr);
                    }''')
t=t[:i]+ch+t[j:]
i=t.index('    static DiscreteHarmonicCirculation\n    solve_harmonic')
j=t.index('    static PrimalCirculationData solve_contour',i)
ch=t[i:j]
for old,new in (
('''        const auto update =
''','''        const auto beginning_wake = MeasureClock::now();
        const auto update =
'''),
('''        const auto rank = update.columns.size();''','''        stage("full_wake", beginning_wake, memory, work);
        const auto beginning_static = MeasureClock::now();
        const auto rank = update.columns.size();'''),
('''        auto factor =
            require(linear::UpdatedPrepared::prepare(op, scales, request.solver_limits, memory));''','''        stage("full_static_and_block", beginning_static, memory, work);
        const auto beginning_factor = MeasureClock::now();
        auto factor =
            require(linear::UpdatedPrepared::prepare(op, scales, request.solver_limits, memory));
        stage("updated_factor", beginning_factor, memory, work);'''),
('''        auto solved = require(linear::solve_linear(''','''        const auto beginning_solve = MeasureClock::now();
        auto solved = require(linear::solve_linear('''),
('''        const auto* words = std::get_if''','''        stage("solve_four", beginning_solve, memory, work);
        const auto* words = std::get_if'''),
('''            const auto offset = drive * order;
''','''            const auto beginning_replay = MeasureClock::now();
            const auto offset = drive * order;
'''),
('''            check.finish();
            if (loads != nullptr)''','''            check.finish();
            stage("original_residual", beginning_replay, memory, work);
            const auto beginning_loads = MeasureClock::now();
            if (loads != nullptr)'''),
('''                    totals = loaded.total;
            }''','''                    totals = loaded.total;
            }
            stage("original_loads", beginning_loads, memory, work);'''),
):
    if ch.count(old)!=1: raise ValueError(old)
    ch=ch.replace(old,new)
p.write_text(t[:i]+ch+t[j:])
