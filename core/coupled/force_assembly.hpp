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
// Split the second pass into the already projected air radius a
// and the projected uniform contribution c*w. With at most b bits
// per numerator and denominator each, a+c*w requires at most 3b+1.
namespace propagation {
inline bool fits(const Rational& x, std::uint64_t bits) {
    return boost::multiprecision::msb(denominator(x)) < bits &&
           (x == 0 || boost::multiprecision::msb(abs(numerator(x))) < bits);
}
struct Pass {
    PgValues absolute;
    bool bounded = true;
};
inline bool uniform(const PgSparseChart& chart, PgValues& scratch, Work& work) {
    for (auto& row : scratch)
        row[0] = 1;
    auto trial = work;
    for (const auto& p : chart.data().pivots) {
        const Rational pivot = abs(p.upper[p.diagonal].weight);
        for (const auto& term : p.upper) {
            if (term.column == p.column)
                continue;
            const Rational weight = abs(term.weight) / pivot;
            trial.check(weight);
            auto& target = scratch[term.column][0];
            target += weight * scratch[p.column][0];
            if (!fits(target, work.cap.integer_bits / 4))
                return false;
            // Replay the three proved checks in chart_detail::add.
            for (unsigned k = 0; k < 3; ++k)
                trial.charge();
        }
    }
    work.actions = trial.actions;
    return true;
}
// Outward propagation through the actual sparse U^-T operation. The
// subsequent L^-T solves for original multipliers only, not free loads.
// Absolute factors may overestimate uncertainty but cannot cancel it.
// With reuse, uniform overwrites the force scratch. Only width is valid;
// Projection::width discards total before returning to the caller.
inline Assembled run(Pass* save, const Pass* reuse, const PgSparseChart& chart,
                     PgChartInput external, const PlateForces& air, const ForceCaps& caps,
                     Work& work, const Rational& internal_width = 0,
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
    const auto bits = work.cap.integer_bits / 4;
    if (reuse && reuse->bounded && fits(internal_width, bits) && uniform(chart, force, work)) {
        for (const auto i : d.free_columns) {
            const Rational extra = force[i][0] * internal_width;
            for (std::size_t k = 0; k < 3; ++k)
                widths[i][k] = reuse->absolute[i][k] + extra;
        }
    } else
        for (const auto& p : d.pivots) {
            const Rational pivot = abs(p.upper[p.diagonal].weight);
            for (const auto& t : p.upper)
                if (t.column != p.column) {
                    add(widths[t.column], widths[p.column], abs(t.weight) / pivot, work);
                    if (save && save->bounded)
                        for (const auto& x : widths[t.column])
                            save->bounded = save->bounded && fits(x, bits);
                }
        }
    PgValues reduced;
    reduced.reserve(d.free_columns.size());
    PgValues basis;
    for (const auto i : d.free_columns) {
        work.charge();
        // Absolute values at each pivot lose cancellations between paths
        // from the SAME input coefficient. When requested, contract one
        // exact chart column before taking magnitudes, as in static J1.
        PgTriple exact{};
        const bool refine = exact_projection && std::ranges::any_of(widths[i], [&](const auto& x) {
                                return x > caps.reduced;
                            });
        if (refine) {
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

            for (std::size_t k = 0; k < n; ++k) {
                work.charge();
                if ((*column)[k][0] == 0)
                    continue;
                auto radius = air.width[k];
                for (auto& x : radius)
                    x += internal_width;
                add(exact, radius, abs((*column)[k][0]), work);
            }
        }
        auto& selected = refine ? exact : widths[i];
        for (const auto& x : selected)
            if (x > caps.reduced)
                throw Failure(Code::PrecisionUnresolved, "j1.reduced_width");
        if (save && save->bounded)
            reduced.push_back(selected);
        else
            reduced.push_back(std::move(selected));
    }
    if (save && save->bounded)
        save->absolute = std::move(widths);
    return {std::move(force), std::move(reduced)};
}
} // namespace propagation
inline Assembled assemble(const PgSparseChart& chart, PgChartInput external, const PlateForces& air,
                          const ForceCaps& caps, Work& work, const Rational& internal_width = 0,
                          const structure::PgTraceLimits* exact_projection = nullptr) {
    return propagation::run(nullptr, nullptr, chart, external, air, caps, work, internal_width,
                            exact_projection);
}
// One transient action, one fixed set of inputs. The first pass already
// reserves the original widths. Retain them before any exact-column
// refinement so the second pass makes its own refinement decisions.
class Projection {
    const PgSparseChart& chart_;
    PgChartInput load_;
    const PlateForces& air_;
    const ForceCaps& caps_;
    Work& work_;
    const structure::PgTraceLimits& bound_;
    propagation::Pass pass_;

public:
    Projection(const PgSparseChart& chart, PgChartInput load, const PlateForces& air,
               const ForceCaps& caps, Work& work, const structure::PgTraceLimits& bound)
        : chart_(chart), load_(load), air_(air), caps_(caps), work_(work), bound_(bound) {}
    Assembled initial(bool retain) {
        return propagation::run(retain ? &pass_ : nullptr, nullptr, chart_, load_, air_, caps_,
                                work_, 0, &bound_);
    }
    PgValues width(const Rational& radius) const {
        return propagation::run(nullptr, pass_.absolute.empty() ? nullptr : &pass_, chart_, load_,
                                air_, caps_, work_, radius, &bound_)
            .width;
    }
};
} // namespace uvlas::coupled::j1::force_detail
