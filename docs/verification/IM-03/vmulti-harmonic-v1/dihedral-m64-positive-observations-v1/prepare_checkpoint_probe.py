from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
s="#include <cstdlib>\n#include <filesystem>\n#include <fstream>\n"+s
anchor='''    using MeasureClock = std::chrono::steady_clock;'''
assert s.count(anchor)==1
s=s.replace(anchor,anchor+'''
    static const char* restored() noexcept { return std::getenv("UVLAS_HARMONIC_RESTORE"); }
    static const char* to_save() noexcept { return std::getenv("UVLAS_HARMONIC_SAVE"); }
    template<class T>
    static void checkpoint(const char* root, const char* filename, std::span<T> values, bool read) {
        static_assert(std::is_trivially_copyable_v<T>);
        if (root == nullptr)
            return;
        const auto name = std::filesystem::path{root} / filename;
        const auto size = static_cast<std::streamsize>(values.size_bytes());
        if (read) {
            if constexpr (std::is_const_v<T>) {
                reject(core::FailureCode::InvalidInput);
            } else {
                std::ifstream stream{name, std::ios::binary};
                stream.read(reinterpret_cast<char*>(values.data()),size);
                if (!stream || stream.peek()!=std::char_traits<char>::eof())
                    reject(core::FailureCode::CheckpointCorrupt);
            }
        } else {
            const auto pending=std::filesystem::path{name.string()+".pending"};
            std::ofstream stream{pending, std::ios::binary};
            stream.write(reinterpret_cast<const char*>(values.data()),size);
            stream.close();
            if (!stream)
                reject(core::FailureCode::ResourceExceeded);
            std::filesystem::rename(pending,name);
        }
    }
''')
i=s.index('    static DiscreteHarmonicWakeUpdate\n    harmonic_wake')
j=s.index('    static ContourSession contour_session',i)
t=s[i:j]
anchor='''        const auto core = contour_bounds(import(require(geometry.core_radius()), work));'''
t=t.replace(anchor,'''        if (const auto root=restored()) {
            checkpoint(root,"wake-coefficients.bin",coefficients.values(),true);
            for (std::size_t i=0; i<count; ++i)
                rows.values()[i].face=assembly.bound.values()[i].panel.face;
            return {geometry.context(),std::move(rows),std::move(columns),std::move(coefficients),work.used};
        }
'''+anchor)
t=t.replace("        work.step();\n        return {geometry.context()",'''        checkpoint(to_save(),"wake-coefficients.bin",coefficients.values(),false);
        work.step();
        return {geometry.context()''')
s=s[:i]+t+s[j:]
i=s.index('    static DiscreteHarmonicCirculation\n    solve_harmonic')
j=s.index('    static PrimalCirculationData solve_contour',i)
t=s[i:j]
anchor='''        auto cross_products = allocate<a::ContourCrossProduct>(memory, solve_order);'''
t=t.replace(anchor,anchor+'''
        if (const auto root=restored()) {
            if (!reflection)
                reject(Code::InvalidInput);
            checkpoint(root,"folded-real-base.bin",base.values(),true);
            checkpoint(root,"original-cross-products.bin",cross_products.values(),true);
        }
''')
anchor='''                    const auto store_row = [&](a::ContourCrossProduct cross) {'''
t=t.replace(anchor,'''                    if (restored()!=nullptr)
                        continue;
'''+anchor)
anchor='''        if (retain_original_coefficients)
            for (std::size_t column'''
t=t.replace(anchor,'''        if (reflection && restored()==nullptr) {
            checkpoint(to_save(),"folded-real-base.bin",base.values(),false);
            checkpoint(to_save(),"original-cross-products.bin",cross_products.values(),false);
        }
'''+anchor)
anchor='''        const auto& physical =
            expanded ? std::get<numerics::TwoWord<Complex>>(expanded->storage()) : *words;'''
t=t.replace(anchor,anchor+'''
        // Proof-bearing product calls rebuild the factorization and certificate.
        // These words are a separate immutable input for diagnosis of a later native replay.
        checkpoint(to_save(),"circulation-high.bin",physical.hi.values(),false);
        checkpoint(to_save(),"circulation-low.bin",physical.lo.values(),false);
''')
s=s[:i]+t+s[j:]
p.write_text(s)
