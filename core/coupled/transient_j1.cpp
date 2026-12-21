#include "coupled/transient_j1.hpp"

#include "structure/pg_chart_detail.hpp"

#include <cmath>
#include <limits>
#include <utility>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::shell;
using namespace structure::chart_detail;
namespace flow = aero::detail;
using numeric::Code;
using numeric::Failure;
using Owner = TransientParent::Owner;
template <class T>
T take(numeric::Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
Rational exact(numeric::WordPair pair) {
    if (!std::isfinite(pair.hi) || !std::isfinite(pair.lo))
        throw Failure(Code::Nonfinite, "j1.words");
    return Rational(pair.hi) + Rational(pair.lo);
}
void check_model(const TransientModel& model, const TransientLimits& limits, Work& work) {
    const auto& grid = model.grid;
    const auto& growth = model.growth;
    work.check(model.plate.step);
    work.check(model.plate.density);
    if (!grid.chordwise || !grid.spanwise || model.plate.step <= 0 || model.plate.density <= 0 ||
        !std::isfinite(model.air_density) || model.air_density <= 0 || exact(growth.radius) <= 0 ||
        (growth.transport != flow::Transport::Free &&
         growth.transport != flow::Transport::Prescribed))
        throw Failure(Code::InvalidInput, "j1.model");
    if (grid.key.model != growth.id.value || grid.key.patch != model.plate.trial.patch.physical ||
        model.plate.step != exact(growth.step))
        throw Failure(Code::StaleGeneration, "j1.step");
    if (grid.chordwise > limits.flow.max_panels / grid.spanwise)
        throw Failure(Code::ResourceExceeded, "j1.panels");
}
bool same(transfer::Key a, transfer::Key b) {
    a.trial = b.trial;
    return a == b;
}
void cap(const ForceCaps& c, Work& work) {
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
Assembled assemble(const PgSparseChart& chart, PgChartInput external, const PlateForces& air,
                   const ForceCaps& caps, Work& work) {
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
    for (const auto i : d.free_columns) {
        work.charge();
        for (const auto& x : widths[i])
            if (x > caps.reduced)
                throw Failure(Code::PrecisionUnresolved, "j1.reduced_width");
        reduced.push_back(std::move(widths[i]));
    }
    return {std::move(force), std::move(reduced)};
}
} // namespace
struct FrameBuilder {
    static Owner make(const TransientModel& model, transfer::Key key, flow::WakeGrowth::Owner wake,
                      PlateHistory current, PlateHistory prior,
                      std::span<const flow::InitialRate> rates, Work& work) {
        work.charge();
        auto frame = std::shared_ptr<TransientParent>(new TransientParent);
        frame->grid_ = model.grid;
        frame->grid_.key = key;
        frame->wake_ = std::move(wake);
        frame->current_ = std::move(current);
        frame->earlier_ = std::move(prior);
        if (!rates.empty())
            frame->initial_.assign(rates.begin(), rates.end());
        frame->material_ = model.plate.trial.material;
        frame->density_ = model.plate.density;
        frame->air_density_ = model.air_density;
        work.charge();
        return frame;
    }
    static aero::ReleaseEpoch verify(const TransientModel& model, const TransientInput& x,
                                     const TransientDirection& dx, Work& work) {
        if (!x.parent || x.parent != dx.parent || x.key != dx.key || !same(model.grid.key, x.key))
            throw Failure(Code::StaleGeneration, "j1.trial");
        const auto& frame = *x.parent;
        const auto& old = frame.grid();
        const auto& wake = *frame.wake();
        const auto& kind = wake.model();
        const auto& iso = model.plate.trial.material;
        if (!same(old.key, x.key) || x.key.trial == old.key.trial ||
            old.chordwise != model.grid.chordwise || old.spanwise != model.grid.spanwise ||
            frame.density_ != model.plate.density || frame.air_density_ != model.air_density ||
            iso.young != frame.material_.young || iso.poisson != frame.material_.poisson ||
            frame.current().id != model.plate.trial.chart.data().id ||
            kind.input_revision != model.growth.input_revision ||
            kind.transport != model.growth.transport ||
            exact(kind.radius) != exact(model.growth.radius) ||
            exact(kind.step) != model.plate.step)
            throw Failure(Code::StaleGeneration, "j1.model_history");
        const auto epoch = wake.epoch().value;
        if (epoch == std::numeric_limits<std::uint64_t>::max())
            throw Failure(Code::ResourceExceeded, "j1.epoch");
        work.check(x.time);
        const auto& h = model.plate.step;
        if (frame.current().time != epoch * h || x.time != frame.current().time + h ||
            frame.earlier().time != frame.current().time - h ||
            (frame.earlier().origin == PlateOrigin::Taylor) != (epoch == 0) ||
            (frame.initial().empty() != (epoch != 0)))
            throw Failure(Code::InvalidInput, "j1.clock");
        return {epoch + 1};
    }
};

numeric::Result<Owner> start_transient(const TransientModel& model, InitialFrame initial,
                                       const TransientLimits& limits,
                                       const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        check_model(model, limits, work);
        const auto& grid = model.grid;
        const auto& growth = model.growth;
        const auto count = static_cast<std::uint64_t>(grid.chordwise) * grid.spanwise;
        if (initial.circulation.size() != count || initial.rates.size() != count)
            throw Failure(Code::InvalidInput, "j1.initial_size");
        storage<unsigned char>(work, count);
        storage<flow::InitialRate>(work, count);
        std::vector<unsigned char> seen(initial.rates.size());
        for (const auto& r : initial.rates) {
            work.charge();
            if (r.face.value >= count || seen[r.face.value])
                throw Failure(Code::InvalidInput, "j1.initial_rate");
            seen[r.face.value] = 1;
            (void)exact(r.rate);
        }
        auto state = take(plate_start(model.plate, 0, initial.structure, initial.acceleration,
                                      limits.plate, stop));
        storage<PgTriple>(work, state.position.size(), 3);
        const PgValues zero(state.position.size());
        const auto motion = take(moving_wing(
            model.plate.trial.patch, grid, {grid.key, state.position, state.initial.velocity, {1}},
            {grid.key, zero, zero, {1}}, limits.mapping, stop));
        auto wake = take(flow::WakeGrowth::start(growth,
                                                 {motion.value.contact,
                                                  initial.circulation,
                                                  initial.wind,
                                                  {0},
                                                  growth.id,
                                                  growth.input_revision},
                                                 limits.flow.growth, stop));
        return FrameBuilder::make(model, grid.key, std::move(wake), std::move(state.initial),
                                  std::move(state.auxiliary), initial.rates, work);
    });
}
numeric::Result<TransientAction>
transient_action(const TransientModel& model, const TransientInput& x, const TransientDirection& dx,
                 const TransientLimits& limits, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        check_model(model, limits, work);
        cap(limits.value, work);
        cap(limits.derivative, work);
        const auto epoch = FrameBuilder::verify(model, x, dx, work);
        const auto& parent = *x.parent;
        if (!parent.wake()->transport_converged())
            throw Failure(Code::NonlinearUnconverged, "j1.transport_parent");
        const auto& trial = model.plate.trial;
        const auto& chart = trial.chart;
        const auto& state = x.structure;
        const auto& delta = dx.structure;
        const auto bound = limits.plate.chart;
        const auto q = take(chart.position(state.position, bound, stop));
        const auto v = take(chart.tangent(state.velocity, bound, stop));
        const auto dq = take(chart.tangent(delta.position, bound, stop));
        const auto dv = take(chart.tangent(delta.velocity, bound, stop));
        auto grid = model.grid;
        grid.key = x.key;
        const auto motion = take(moving_wing(trial.patch, grid, {x.key, q, v, {1}},
                                             {x.key, dq, dv, {1}}, limits.mapping, stop));
        const auto& map = motion.value;
        const flow::UnsteadyInput input{parent.wake(), map.contact,     map.kinematics,
                                        map.stations,  x.positions,     parent.initial(),
                                        epoch,         model.growth.id, model.growth.input_revision,
                                        x.wind,        x.origin,        model.air_density};
        storage<flow::InitialRate>(work, parent.initial().size());
        std::vector<flow::InitialRate> fixed;
        fixed.reserve(parent.initial().size());
        for (const auto& rate : parent.initial()) {
            work.charge();
            fixed.push_back({rate.face, {}});
        }
        const flow::UnsteadyDirection direction{parent.wake(),
                                                map.kinematics,
                                                flow::FixedHistory{},
                                                motion.bound,
                                                motion.dofs,
                                                {},
                                                motion.stations,
                                                dx.positions,
                                                fixed,
                                                dx.wind,
                                                dx.origin,
                                                {},
                                                {},
                                                flow::EliminateCirculation{}};
        auto flow_result = take(flow::linearize_unsteady(input, direction, limits.flow,
                                                         limits.tangent_residual_scale, stop));
        auto loads = take(plate_forces(motion, flow_result, limits.mapping.actions, stop));
        auto f = assemble(chart, state.load, loads.value, limits.value, work);
        auto df = assemble(chart, delta.load, loads.derivative, limits.derivative, work);
        auto structure_result = take(plate_bdf2(
            model.plate, x.time, {state.position, state.velocity, {chart.data().id, f.total}},
            {delta.position, delta.velocity, {chart.data().id, df.total}},
            {parent.current(), parent.earlier()}, {}, limits.plate, stop));
        const auto& endpoint = structure_result.value.endpoint;
        storage<PgTriple>(work, 2 * (endpoint.position.size() + endpoint.velocity.size()), 3);
        auto next = FrameBuilder::make(model, x.key, flow_result.value.candidate, endpoint,
                                       parent.current(), {}, work);
        return TransientAction{x.parent,
                               std::move(next),
                               std::move(structure_result),
                               std::move(flow_result),
                               std::move(loads),
                               std::move(f.width),
                               std::move(df.width),
                               map.error,
                               motion.direction_error};
    });
}
} // namespace uvlas::coupled::j1
