from pathlib import Path
import sys
root=Path(sys.argv[1])
p=root/"timed_discrete.cpp"
s=p.read_text()
s='#include <chrono>\n#include <cstdio>\n'+s
def point(anchor,text,after=True):
    global s
    if s.count(anchor)!=1: raise ValueError(anchor)
    s=s.replace(anchor,anchor+text if after else text+anchor)
point('''    static constexpr std::size_t max_contour_workers = 4;''','''
    using ProbeClock = std::chrono::steady_clock;
    static bool sample_row(std::size_t i) {
        return i % 512 == 0 || i % 512 == 511;
    }
    static void probe_report(const char* phase, ProbeClock::time_point start,
                             const core::ResourcePlan& memory, const p::Work& work) {
        std::fprintf(stderr, "stage=%s seconds=%.6f cumulative_bytes=%llu work=%llu\\n", phase,
                     std::chrono::duration<double>(ProbeClock::now()-start).count(),
                     static_cast<unsigned long long>(memory.allocated_bytes()),
                     static_cast<unsigned long long>(work.used));
        std::fflush(stderr);
    }
''')
start=s.index('    static DiscreteHarmonicWakeUpdate\n    harmonic_wake')
end=s.index('    static ContourSession contour_session',start)
piece=s[start:end]
piece=piece.replace('        const auto& stop = work.stop;', '        const auto started = ProbeClock::now();\n        const auto& stop = work.stop;')
piece=piece.replace('        contour_ranges(\n            count', '        probe_report("dynamic_prepare", started, memory, work);\n        const auto evaluating = ProbeClock::now();\n        contour_ranges(\n            count')
piece=piece.replace('                    rows.values()[i].face = row.panel.face;', '''                    rows.values()[i].face = row.panel.face;
                    if (!sample_row(i))
                        continue;''')
piece=piece.replace('        work.step();\n        return {geometry.context()', '        probe_report("dynamic_64_rows", evaluating, memory, work);\n        work.step();\n        return {geometry.context()')
s=s[:start]+piece+s[end:]
start=s.index('    static DiscreteHarmonicCirculation\n    solve_harmonic')
end=s.index('    static PrimalCirculationData solve_contour',start)
piece=s[start:end]
piece=piece.replace('        const auto update =\n', '        const auto dynamic_start = ProbeClock::now();\n        const auto update =\n')
piece=piece.replace('        const auto rank = update.columns.size();','''        probe_report("total_dynamic", dynamic_start, memory, work);
        const auto static_start = ProbeClock::now();
        const auto rank = update.columns.size();''')
piece=piece.replace('        contour_ranges(\n            order, workers, work,','''        probe_report("static_prepare", static_start, memory, work);
        const auto static_evaluation = ProbeClock::now();
        contour_ranges(
            order, workers, work,''',1)
piece=piece.replace('''                for (std::size_t row = first; row < last; ++row) {
                    const auto& item = bound[row];''','''                for (std::size_t row = first; row < last; ++row) {
                    if (!sample_row(row))
                        continue;
                    const auto& item = bound[row];''',1)
i=piece.index('        if (retain_original_coefficients)\n            for')
piece=piece[:i]+'''        probe_report("static_32_rows", static_evaluation, memory, work);
        // Deliberately stop after the stage samples. Partial matrices never reach the solver.
        reject(Code::Cancelled);
'''+piece[i:]
s=s[:start]+piece+s[end:]
p.write_text(s)
