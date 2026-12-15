from pathlib import Path
import sys
where=Path(sys.argv[1])
p=where/"formal_case.cpp"
s=p.read_text()
s=s.replace('"Formal positive product four-drive solve"','"Representative first original residual replay"')
start=s.index('    const auto result = take(solve());')
s=s[:start]+'''    const auto result=solve();
    REQUIRE_FALSE(result);
    CHECK(result.error().code==Cancelled);
}
'''
p.write_text(s)
p=where/"timed_discrete.cpp"
s=p.read_text()
s='#include <cstdio>\n#include <cstdlib>\n#include <fstream>\n'+s
s=s.replace('    static constexpr std::size_t max_contour_workers = 4;', '''    static constexpr std::size_t max_contour_workers = 4;
    static bool diagnose_row(std::size_t row) {
        // Extensive chord offsets, plus the inner and outer TE rows of each patch.
        const auto patch = row % 4096;
        return patch == 4032 || patch == 4033 || patch == 4094 || patch == 4095 ||
               patch == 0 || patch == 63 || patch == 1024 || patch == 1087 ||
               patch == 2048 || patch == 2111 || patch == 3072 || patch == 3135;
    }
''')
i=s.index('    static DiscreteHarmonicWakeUpdate\n    harmonic_wake')
j=s.index('    static ContourSession contour_session',i)
t=s[i:j].replace('                    rows.values()[i].face = row.panel.face;',
                  '''                    rows.values()[i].face = row.panel.face;
                    if (!diagnose_row(i))
                        continue;''')
s=s[:i]+t+s[j:]
i=s.index('        struct WakePair {',s.index('    static DiscreteHarmonicCirculation\n    solve_harmonic'))
j=s.index('    static PrimalCirculationData solve_contour',i)
t=s[i:j]
t=r'''        if (!reflection)
            reject(Code::InvalidInput);
        auto operator_rows = retain_operator(input, assembly, limits, memory, work);
        auto& owner = operator_rows.values().front();
        const auto& contour = prepare_contour(input, owner, limits, memory, work);
        auto session = contour_session(contour,limits,memory);
        auto real_strengths = allocate<a::ContourInterval>(memory, owner.transfer.size());
        auto imag_strengths = allocate<a::ContourInterval>(memory, owner.transfer.size());
        auto amplitudes = allocate<Pair>(memory, order);
        const auto path = std::getenv("UVLAS_FORMAL_REPLAY_CIRCULATION");
        if (path == nullptr)
            reject(Code::InvalidInput);
        std::ifstream stream(path,std::ios::binary);
        for (auto& amplitude : amplitudes.values()) {
            double real{}, imag{};
            stream.read(reinterpret_cast<char*>(&real),sizeof(real));
            stream.read(reinterpret_cast<char*>(&imag),sizeof(imag));
            if (!stream)
                reject(Code::InvalidInput);
            amplitude = {checked_word(real),checked_word(imag)};
        }
        for (std::size_t i = 0; i < real_strengths.size(); ++i) {
            const auto& source = owner.transfer.values()[i];
            if (!source)
                reject(Code::InvalidInput);
            const auto& value = amplitudes.values()[source->column];
            real_strengths.values()[i] = contour_bounds(source->reverse ? p::negate(value[0],work) : value[0]);
            imag_strengths.values()[i] = contour_bounds(source->reverse ? p::negate(value[1],work) : value[1]);
        }
        auto native = allocate<a::ContourInterval>(memory,owner.ids.size());
        auto projected = allocate<a::ContourInterval>(memory,order);
        const auto interval = [](a::ContourInterval coeff) {
            return p::Interval{checked_word(coeff.lower).lower,checked_word(coeff.upper).upper};
        };
        for (std::size_t row=0; row<order; ++row) {
            if (!diagnose_row(row))
                continue;
            const auto reduced = reflection->reduced.values()[row];
            const auto rep = representative(reduced);
            const auto& sample = input.collocations[bound[row].caller];
            const auto& row_query = input.collocations[bound[rep].caller];
            auto cross = a::ContourCrossProduct::EndpointRelative;
            const auto normal = qualify_normal(geometry,bound[row].panel,sample,work);
            const auto rep_normal = qualify_normal(geometry,bound[rep].panel,row_query,work);
            const auto do_project = [&](a::ContourCrossProduct method) {
                project_contour_row(contour,session,row_query.query,rep_normal,owner,native.values(),
                                     projected.values(),limits,work,method);
                return std::ranges::all_of(reflection->rows.values(),[&](const auto& pair) {
                    return contour_center(add_contour(projected.values()[pair.first],
                                                       projected.values()[pair.second]),
                                          request.matrix_absolute).has_value();
                });
            };
            const auto velocity = [&](std::span<const a::ContourInterval> strengths) {
                return dot(normal,apply_contour(contour,session,sample.query,{},strengths,limits,work,cross),work);
            };
            const char* phase_name = "static_coefficient";
            try {
                if (!do_project(cross)) {
                    cross = a::ContourCrossProduct::MidpointRelative;
                    if (!do_project(cross))
                        reject(Code::PrecisionUnresolved);
                }
                phase_name = "static_action";
                Pair value{velocity(real_strengths.values()),velocity(imag_strengths.values())};
                const auto static_real = contour_bounds(value[0]);
                const auto static_im = contour_bounds(value[1]);
                Pair wake{};
                phase_name = "dynamic_action";
                for (std::size_t col = 0; col < rank; ++col) {
                    const auto& coeff = update.coefficients.values()[col*order+row];
                    const auto& x = amplitudes.values()[selected.values()[col]];
                    const auto real = p::subtract(p::multiply(interval(coeff.real),x[0],work),
                                                    p::multiply(interval(coeff.imaginary),x[1],work),work);
                    const auto imag = p::add(p::multiply(interval(coeff.real),x[1],work),
                                             p::multiply(interval(coeff.imaginary),x[0],work),work);
                    value[0] = p::add(value[0],real,work);
                    value[1] = p::add(value[1],imag,work);
                    wake[0] = p::add(wake[0],real,work);
                    wake[1] = p::add(wake[1],imag,work);
                }
                phase_name = "original_residual";
                for (std::size_t part = 0; part < 2; ++part)
                    value[part] = p::subtract(value[part],
                        import(part == 0 ? drives.front()[row].real : drives.front()[row].imaginary,work),work);
                const auto r = contour_bounds(value[0]), j = contour_bounds(value[1]);
                const auto wr=contour_bounds(wake[0]), wi=contour_bounds(wake[1]);
                std::fprintf(stderr, "row=%zu face=%llu static=%.17g,%.17g,%.17g,%.17g dynamic=%.17g,%.17g,%.17g,%.17g residual=%.17g,%.17g,%.17g,%.17g tolerance=%.17g cross=%d\n",
                       row,static_cast<unsigned long long>(bound[row].panel.face.value()),static_real.lower,static_real.upper,
                       static_im.lower,static_im.upper,wr.lower,wr.upper,wi.lower,wi.upper,
                       r.lower,r.upper,j.lower,j.upper,
                       request.original_absolute*request.scales.residual[row],static_cast<int>(cross));
            } catch (const core::Failure& e) {
                std::fprintf(stderr,"row_error=%zu phase=%s code=%d\n",row,phase_name,static_cast<int>(e.code));
            } catch (const p::ArithmeticFailure& e) {
                std::fprintf(stderr,"row_error=%zu phase=%s code=%d\n",row,phase_name,static_cast<int>(e.code));
            }
            std::fflush(stderr);
        }
        reject(Code::Cancelled);
    }

'''
p.write_text(s[:i]+t+s[j:])
