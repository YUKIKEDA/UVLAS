#include "coupled/advance_j1.hpp"

#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"

#include <cmath>
#include <limits>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::chart_detail;
using numeric::Code;
using numeric::Failure;
namespace flow = aero::detail;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
Rational exact(numeric::WordPair x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Failure(Code::Nonfinite, "j1.predict");
    return Rational(x.hi) + Rational(x.lo);
}
StepPrediction predict(const TransientModel& m, const AdvanceInput& x, const AdvanceLimits& c,
                       Work& work) {
    const auto& plate = m.plate;
    const auto& chart = plate.trial.chart;
    const auto& d = chart.data();
    const auto& h = plate.step;
    const auto& metres = c.solve.endpoint.mapping.conversion.metres;
    work.check(h);
    work.check(metres);
    work.check(c.acceleration_gap);
    if (!x.parent || h <= 0 || metres < 0 || c.acceleration_gap < 0)
        throw Code::InvalidInput;
    const auto& p = *x.parent;
    const auto& wake = *p.wake();
    if (!p.matches_model(m) || exact(m.growth.step) != h ||
        m.growth.id.value != p.grid().key.model || plate.trial.patch.physical != p.grid().key.patch)
        throw Code::StaleGeneration;
    if (!wake.transport_converged())
        throw Failure(Code::NonlinearUnconverged, "j1.predict.parent");
    for (unsigned k = 0; k < 3; ++k) {
        work.check(exact(x.wind[k]));
        work.check(exact(x.origin[k]));
    }
    validate(x.load, d.id, chart.equations().data().columns, work);
    const auto n = d.free_columns.size();
    const auto rows = wake.rows();
    const auto front = wake.front();
    const auto cap = c.solve.endpoint.flow.growth.material_points;
    auto key = p.grid().key;
    if (key.trial == std::numeric_limits<std::uint64_t>::max() ||
        wake.material_epoch().value == std::numeric_limits<std::uint64_t>::max() ||
        rows.size() > cap || front.size() > cap - rows.size() ||
        front.size() > std::numeric_limits<std::size_t>::max() - rows.size())
        throw Code::ResourceExceeded;
    ++key.trial;
    storage<PgTriple>(work, n, 3);
    storage<flow::MaterialPosition>(work, rows.size() + front.size());
    const auto& now = p.current();
    validate({now.id, now.position}, d.id, n, work);
    validate({now.id, now.velocity}, d.id, chart.equations().data().columns, work);
    StepPrediction out{key, now.position, {}};
    // The chart is fixed affine: only the free columns of physical v
    // are rates of the stored free r. Never advance constrained columns.
    for (std::size_t i = 0; i < n; ++i)
        add(out.position[i], now.velocity[d.free_columns[i]], h, work);
    out.positions.reserve(rows.size() + front.size());
    Rational error{};
    const bool prescribed = m.growth.transport == flow::Transport::Prescribed;
    // Solve the two distinct transport stencils for their end positions.
    // Freeze the parent fluid speed for a free-wake *guess* only. Both
    // stencils are re-evaluated with the actual velocity at each trial.
    auto point = [&](aero::Material id, const aero::Position& position,
                     const flow::TransportVector& speed, const aero::Position* prior) {
        aero::Position next{};
        for (unsigned k = 0; k < 3; ++k) {
            work.charge();
            const Rational here = exact(position[k]);
            const Rational u = grid::read(speed[k]).first;
            const Rational v = prescribed && !wake.prescribed_sheet() ? exact(x.wind[k]) : u;
            Rational value;
            if (prior)
                value = here + (here - exact((*prior)[k]) + 2 * h * v) / 3;
            else
                value = here + h * (u + v) / 2;
            work.check(value);
            next[k] = grid::pack(value, error, metres);
        }
        out.positions.push_back({id, next});
    };
    for (const auto& row : rows)
        point(row.id, row.position, row.velocity,
              row.stencil == flow::Stencil::Initial ? nullptr : &row.parent);
    for (const auto& node : front)
        point({node.id.point, wake.material_epoch()}, node.position, node.velocity, nullptr);
    work.charge();
    return out;
}
} // namespace
numeric::Result<StepPrediction> predict_transient(const TransientModel& model,
                                                  const AdvanceInput& x, const AdvanceLimits& c,
                                                  const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{c.work, stop};
        return predict(model, x, c, work);
    });
}
numeric::Result<AcceptedStep> advance_transient(const TransientModel& model, const AdvanceInput& x,
                                                const AdvanceLimits& c, const std::stop_token& stop,
                                                numeric::ExecutionBudget* execution) noexcept {
    return attempt([&] {
        const auto check = [&] {
            if (execution)
                (void)take(execution->inspect(stop));
            else if (stop.stop_requested())
                throw Failure(Code::Cancelled, "j1.advance");
        };
        check();
        const auto guess = take(predict_transient(model, x, c, stop));
        const TransientSeed seed{
            x.parent, guess.key, {x.parent->current().id, guess.position}, x.load, guess.positions,
            x.wind,   x.origin};
        auto step = take(solve_transient(model, seed, c.solve, stop, execution));
        check();
        const RecoveryLimits limits{
            c.solve.endpoint,  c.max_unknowns, c.work, 0, Rational(c.solve.force_tolerance),
            c.acceleration_gap};
        auto recovered = take(recover_step(model, seed, step, limits, stop));
        check();
        return AcceptedStep{std::move(step), std::move(recovered)};
    });
}
} // namespace uvlas::coupled::j1
