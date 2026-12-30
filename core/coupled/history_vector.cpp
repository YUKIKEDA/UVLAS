#include "coupled/history_vector.hpp"

#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"

#include <cmath>
#include <limits>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::chart_detail;
using Word = numeric::WordPair;
template <class T>
T checked(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
void finite(Word x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Failure(Code::InvalidInput, "j1.history.nonfinite");
}
double outward(const Q& gap) {
    double value = gap.convert_to<double>();
    if (gap < 0 || !std::isfinite(value))
        throw Code::PrecisionUnresolved;
    if (Q(value) < gap)
        value = std::nextafter(value, std::numeric_limits<double>::infinity());
    if (!std::isfinite(value) || Q(value) < gap)
        throw Code::PrecisionUnresolved;
    return value;
}
} // namespace
numeric::Result<void> HistoryProduct::require_complete() const noexcept {
    if (values.empty() || values.size() != component_error.size())
        return std::unexpected(Failure(Code::InvalidInput, "j1.history.size"));
    for (const auto& error : component_error)
        if (!error || !std::isfinite(*error) || *error < 0)
            return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.history.error"));
    return {};
}
numeric::Result<std::size_t> history_dimension(const TransientModel& m,
                                               const TransientParent::Owner& p) noexcept {
    return attempt([&] {
        if (!p || !p->wake() || !p->initial().empty())
            throw Code::InvalidInput;
        if (!p->matches_model(m))
            throw Code::StaleGeneration;
        const auto& w = *p->wake();
        const auto& chart = m.plate.trial.chart.data();
        if (p->current().id != chart.id || p->earlier().id != chart.id)
            throw Code::StaleGeneration;
        const auto te = w.geometry()->topology().trailing().size();
        if (w.bands().size() <= te || w.prior_circulation().size() != w.circulation().size())
            throw Code::InvalidInput;
        std::size_t n = w.bands().size() - te;
        auto add = [&](std::size_t count, std::size_t stride) {
            if (count > (std::numeric_limits<std::size_t>::max() - n) / stride)
                throw Code::ResourceExceeded;
            n += stride * count;
        };
        add(chart.free_columns.size(), 12);
        add(w.circulation().size(), 2);
        add(w.rows().size(), 6);
        return n;
    });
}
numeric::Result<HistoryProduct>
apply_history_vector(const TransientModel& m, const TransientInput& x,
                     aero::detail::FixedAge window, std::span<const Word> values,
                     const Rational& limit, const TransientControls& c, const std::stop_token& stop,
                     numeric::ExecutionBudget* execution, FixedAgeWorkspace* reusable) noexcept {
    return attempt([&] {
        Work work{c.endpoint.plate.integration, stop};
        work.check(limit);
        if (limit < 0 || values.size() != checked(history_dimension(m, x.parent)))
            throw Code::InvalidInput;
        const auto& chart = m.plate.trial.chart;
        const auto& columns = chart.data().free_columns;
        const auto& w = *x.parent->wake();
        const auto released =
            w.bands().first(w.bands().size() - w.geometry()->topology().trailing().size());
        storage<Word>(work, values.size());
        storage<std::optional<double>>(work, values.size());
        storage<aero::detail::PastMotion>(work, w.rows().size());
        storage<aero::detail::BandVariation>(work, released.size());
        storage<std::array<aero::detail::CirculationVariation, 2>>(work, w.circulation().size());
        for (int i = 0; i < 2; ++i) {
            storage<PgTriple>(work, columns.size(), 3);
            storage<PgTriple>(work, chart.equations().data().columns, 3);
        }
        storage<PgTriple>(work, columns.size(), 3);
        auto input = values;
        auto read = [&] {
            work.charge();
            if (input.empty())
                throw Code::InvalidInput;
            const auto z = input.front();
            input = input.subspan(1);
            finite(z);
            return z;
        };
        auto free_field = [&] {
            PgValues field(columns.size());
            for (auto& row : field)
                for (auto& v : row) {
                    const auto z = read();
                    v = Q(z.hi) + Q(z.lo);
                    work.check(v);
                }
            return field;
        };
        auto tangent = [&](const PgValues& v) {
            return checked(chart.tangent({chart.data().id, v}, c.endpoint.plate.chart, stop));
        };
        auto history = [&](const shell::PlateHistory& state) {
            return shell::PlateHistory{state.id, state.time, free_field(), tangent(free_field()),
                                       state.origin};
        };
        StepVariation d{};
        d.owner = x.parent;
        d.current = history(x.parent->current());
        d.earlier = history(x.parent->earlier());
        d.circulation.reserve(w.circulation().size());
        d.prior.reserve(w.prior_circulation().size());
        d.material.reserve(w.rows().size());
        d.released.reserve(released.size());
        for (const auto& g : w.circulation())
            d.circulation.push_back({g.face, read()});
        for (const auto& g : w.prior_circulation())
            d.prior.push_back({g.face, read()});
        for (const auto& r : w.rows())
            d.material.push_back({r.id, {read(), read(), read()}, {read(), read(), read()}});
        for (const auto& b : released)
            d.released.push_back({b.trailing, b.epoch, read()});
        if (!input.empty())
            throw Code::InvalidInput;
        auto step =
            checked(apply_fixed_age_linearization(m, x, d, window, c, stop, execution, reusable));
        const auto& next = step.next;
        std::vector<Word> y;
        y.reserve(values.size());
        std::vector<std::optional<double>> errors;
        errors.reserve(values.size());
        Q peak{};
        auto put = [&](Word z, std::optional<double> error) {
            work.charge();
            finite(z);
            if (y.size() == values.size())
                throw Code::StaleGeneration;
            y.push_back(z);
            errors.push_back(error);
        };
        // Packing is the only source of error on the earlier state.
        // The new state additionally needs a forward bound on the solve.
        auto pack = [&](const PgValues& field, bool shift) {
            for (const auto& row : field)
                for (const auto& v : row) {
                    Q gap{};
                    const auto z = grid::pack(v, gap, limit);
                    peak = std::max(peak, gap);
                    put(z, shift ? std::optional{outward(gap)} : std::nullopt);
                }
        };
        for (const auto* h : {&next.current, &next.earlier}) {
            const bool shift = h == &next.earlier;
            pack(h->position, shift);
            PgValues v;
            v.reserve(columns.size());
            for (const auto i : columns)
                v.push_back(h->velocity.at(i));
            if (tangent(v) != h->velocity)
                throw Failure(Code::PrecisionUnresolved, "j1.history.chart");
            pack(v, shift);
        }
        for (const auto& g : next.circulation)
            put(g.delta, std::nullopt);
        for (const auto& g : next.prior)
            put(g.delta, 0.);
        // Use the trial stencil before the age IDs are rebound. A survivor
        // copies the old position verbatim. A new material point starts
        // at the parent's mapped TE, with its own conversion enclosure.
        const auto rows = step.action.candidate->wake()->rows();
        if (rows.size() != next.material.size())
            throw Code::StaleGeneration;
        const auto attached = outward(step.parent_mapping_error.metres);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& r = next.material[i];
            for (auto z : r.position)
                put(z, std::nullopt);
            const auto old = rows[i].stencil == aero::detail::Stencil::Birth ? attached : 0.;
            for (auto z : r.previous)
                put(z, old);
        }
        // Surviving strengths and the released signed parent circulation
        // are exact two-word copies. The new attached trace is not a slot.
        for (const auto& b : next.released)
            put(b.mu, 0.);
        if (y.size() != values.size())
            throw Code::StaleGeneration;
        return HistoryProduct{std::move(y), peak, std::move(step), std::move(errors)};
    });
}
} // namespace uvlas::coupled::j1
