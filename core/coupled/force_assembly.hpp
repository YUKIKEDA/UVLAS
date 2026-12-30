#pragma once
#include "coupled/transient_j1.hpp"
#include "structure/pg_chart_detail.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::coupled::j1::force_detail {
using numeric::Code;
using numeric::Failure;
using structure::PgChartInput;
using structure::PgSparseChart;
using structure::PgTriple;
using structure::PgValues;
using structure::Rational;
using structure::chart_detail::add;
using structure::chart_detail::storage;
using structure::chart_detail::validate;
using structure::chart_detail::Work;
inline void cap(const ForceCaps& c, Work& work) {
    work.check(c.original);
    work.check(c.reduced);
    if (c.original < 0 || c.reduced < 0)
        throw Failure(Code::InvalidInput, "j1.force_cap");
}
struct Assembled {
    PgValues total, width;
};
// Outward propagation through the actual sparse U^-T operation. The
// subsequent L^-T solves for original multipliers only, not free loads.
// Absolute factors may overestimate uncertainty but cannot cancel it.
inline Assembled assemble(const PgSparseChart& chart, PgChartInput external, const PlateForces& air,
                          const ForceCaps& caps, Work& work, const Rational& internal_width = 0,
                          const structure::PgTraceLimits* exact_projection = nullptr) {
    const auto& d = chart.data();
    const auto n = chart.equations().data().columns;
    validate(external, d.id, n, work);
    validate({d.id, air.width}, d.id, n, work);
    validate({d.id, air.force}, d.id, n, work);
    storage<PgTriple>(work, 2ULL * n + d.free_columns.size(), 3);
    auto widths = air.width;
    auto force = air.force;
    for (std::size_t i = 0; i < n; ++i) {
        add(force[i], external.values[i], 1, work);
        for (auto& x : widths[i])
            x += internal_width;
        for (const auto& x : widths[i])
            if (x < 0 || x > caps.original)
                throw Failure(Code::PrecisionUnresolved, "j1.force_width");
    }
    for (const auto& p : d.pivots) {
        const Rational pivot = abs(p.upper[p.diagonal].weight);
        for (const auto& t : p.upper)
            if (t.column != p.column)
                add(widths[t.column], widths[p.column], abs(t.weight) / pivot, work);
    }
    PgValues reduced;
    reduced.reserve(d.free_columns.size());
    PgValues basis;
    for (const auto i : d.free_columns) {
        work.charge();
        // Absolute values at each pivot lose cancellations between paths
        // from the SAME input coefficient. When requested, contract one
        // exact chart column before taking magnitudes, as in static J1.
        if (exact_projection &&
            std::ranges::any_of(widths[i], [&](const auto& x) { return x > caps.reduced; })) {
            if (basis.empty()) {
                storage<PgTriple>(work, d.free_columns.size(), 3);
                basis.resize(d.free_columns.size());
            }
            const auto j = reduced.size();
            basis[j][0] = 1;
            const auto column = chart.tangent({d.id, basis}, *exact_projection, work.stop);
            basis[j][0] = 0;
            if (!column)
                throw column.error();
            widths[i] = {};
            for (std::size_t k = 0; k < n; ++k) {
                work.charge();
                if ((*column)[k][0] == 0)
                    continue;
                auto radius = air.width[k];
                for (auto& x : radius)
                    x += internal_width;
                add(widths[i], radius, abs((*column)[k][0]), work);
            }
        }
        for (const auto& x : widths[i])
            if (x > caps.reduced)
                throw Failure(Code::PrecisionUnresolved, "j1.reduced_width");
        reduced.push_back(std::move(widths[i]));
    }
    return {std::move(force), std::move(reduced)};
}
} // namespace uvlas::coupled::j1::force_detail
