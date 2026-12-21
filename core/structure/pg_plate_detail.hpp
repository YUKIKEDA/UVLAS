#pragma once
#include "structure/pg_chart_detail.hpp"
#include "structure/pg_plate_action.hpp"
namespace uvlas::structure::shell::plate_detail {
using namespace chart_detail;
using Exponent = std::array<unsigned, 3>;
struct Dimensions {
    unsigned cells;
    PgTriple half;
    Q volume, area;
};
Dimensions dimensions(const PlateTrial&, Work&);
std::pair<Q, Q> lame(const Isotropic&, Work&);
template <class Apply>
void transform(const PgTransform& t, const Apply& apply, Work& work) {
    const auto units = t.units();
    const auto den = boost::multiprecision::cpp_int(1) << t.bits();
    for (unsigned j = 0; j < t.basis().basis.size(); ++j)
        for (unsigned i = 0; i <= j; ++i) {
            work.charge();
            const auto& u = units[j * (j + 1) / 2 + i];
            if (u != 0)
                apply(i, j, Q(boost::multiprecision::cpp_int(u), den));
        }
}
template <class Gradient, class Face>
void visit(const PlateTrial& trial, const Dimensions& d, const Gradient& gradient, const Face& face,
           Work& work) {
    const auto& b = trial.patch.transform.basis();
    const Q scale = d.half[2] / trial.patch.frame.length;
    const std::array<Q, 3> factor{1, scale, scale * scale / 2};
    for (unsigned i = 0; i < b.basis.size(); ++i) {
        for (const auto& term : b.basis[i]) {
            work.charge();
            const auto& r = b.rows.at(term.column);
            const Exponent k{r.power.first, r.power.second, static_cast<unsigned>(r.field)};
            const Q v = term.weight * factor.at(k[2]);
            if (r.s + 1 == d.cells)
                face(i, k, v);
            for (unsigned j = 0; j < 3; ++j)
                if (k[j] > 0) {
                    auto reduced = k;
                    --reduced[j];
                    const Q derivative = v * k[j] / d.half[j];
                    work.check(derivative);
                    gradient(i, r.s * d.cells + r.t, j, reduced, derivative);
                }
        }
    }
}
} // namespace uvlas::structure::shell::plate_detail
