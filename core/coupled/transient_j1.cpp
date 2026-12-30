#include "coupled/transient_j1.hpp"

#include "coupled/force_assembly.hpp"
#include "coupled/inherited_flow.hpp"
#include "coupled/material_parent.hpp"
#include "coupled/steady_parent.hpp"
#include "coupled/transient_history_detail.hpp"
#include "structure/pg_chart_detail.hpp"

#include <bit>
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
using force_detail::assemble;
using force_detail::cap;
} // namespace
struct FrameBuilder {
    static Owner make(const TransientModel& model, transfer::Key key, flow::WakeGrowth::Owner wake,
                      PlateHistory current, PlateHistory prior,
                      std::span<const flow::InitialRate> rates, Work& work,
                      const Owner& source = {}) {
        work.charge();
        auto frame = std::shared_ptr<TransientParent>(new TransientParent);
        frame->source_ = source;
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
    static bool from_parent(const TransientParent& next, const Owner& parent) {
        return next.source_.lock() == parent;
    }
    static void verify_model(const TransientModel& model, const TransientParent& frame) {
        const auto& old = frame.grid();
        const auto& wake = *frame.wake();
        const auto& kind = wake.model();
        const auto& iso = model.plate.trial.material;
        if (!same(old.key, model.grid.key) || old.chordwise != model.grid.chordwise ||
            old.spanwise != model.grid.spanwise || frame.density_ != model.plate.density ||
            frame.air_density_ != model.air_density || iso.young != frame.material_.young ||
            iso.poisson != frame.material_.poisson ||
            frame.current().id != model.plate.trial.chart.data().id ||
            kind.input_revision != model.growth.input_revision ||
            kind.transport != model.growth.transport ||
            exact(kind.radius) != exact(model.growth.radius) ||
            exact(kind.step) != model.plate.step)
            throw Failure(Code::StaleGeneration, "j1.model_history");
    }
    static aero::ReleaseEpoch verify(const TransientModel& model, const TransientInput& x,
                                     const TransientDirection& dx, Work& work) {
        if (!x.parent || x.parent != dx.parent || x.key != dx.key || !same(model.grid.key, x.key))
            throw Failure(Code::StaleGeneration, "j1.trial");
        const auto& frame = *x.parent;
        verify_model(model, frame);
        if (x.key.trial == frame.grid().key.trial)
            throw Failure(Code::StaleGeneration, "j1.trial");
        const auto& wake = *frame.wake();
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

bool TransientParent::matches_model(const TransientModel& model) const noexcept try {
    FrameBuilder::verify_model(model, *this);
    return true;
} catch (...) {
    return false;
}

numeric::Result<Owner>
initial::material_parent(const TransientModel& model, flow::WakeGrowth::Owner wake,
                         const PlateStart& state, std::span<const flow::InitialRate> rates,
                         const TransientLimits& limits, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        check_model(model, limits, work);
        if (!wake || wake->epoch().value || wake->model().id.value != model.growth.id.value ||
            (model.growth.transport == flow::Transport::Free ? !wake->free_intervals()
                                                             : !wake->prescribed_sheet()) ||
            rates.size() != wake->circulation().size() || state.initial.time != 0 ||
            state.auxiliary.origin != PlateOrigin::Taylor ||
            state.auxiliary.time != -model.plate.step)
            throw Code::StaleGeneration;
        storage<flow::InitialRate>(work, rates.size());
        storage<PgTriple>(work, state.initial.position.size(), 3);
        storage<PgTriple>(work, state.initial.velocity.size(), 3);
        storage<PgTriple>(work, state.auxiliary.position.size(), 3);
        storage<PgTriple>(work, state.auxiliary.velocity.size(), 3);
        auto parent = FrameBuilder::make(model, model.grid.key, std::move(wake), state.initial,
                                         state.auxiliary, rates, work);
        FrameBuilder::verify_model(model, *parent);
        return parent;
    });
}
numeric::Result<Owner> steady_free_parent(const TransientModel& model, const FreeEquilibrium& eq,
                                          const NewtonLimits& options,
                                          const TransientLimits& limits,
                                          const std::stop_token& stop,
                                          numeric::ExecutionBudget* execution) noexcept {
    const auto& steady = options.tangent.value;
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        work.charge();
        check_model(model, limits, work);
        if (execution)
            (void)take(execution->inspect(stop));
        const auto& a = eq.branch.conditions;
        const auto& trial = model.plate.trial;
        const auto& grid = model.grid;
        const auto& growth = model.growth;
        if (growth.transport != flow::Transport::Free)
            throw Code::InvalidInput;
        if (!same(grid.key, a.key) || grid.chordwise != a.chordwise ||
            grid.spanwise != a.spanwise || model.air_density != a.density ||
            model.plate.step != a.step || exact(growth.radius) != exact(a.core_radius))
            throw Code::StaleGeneration;
        if (eq.wake.size() > limits.flow.growth.material_points)
            throw Code::ResourceExceeded;
        const auto inc = std::array{take(initial_increment(
            trial.patch, PgPolynomialField{}, PgPolynomialField{}, steady.plate.chart, stop))};
        const auto seed =
            take(inherit_free_material(trial, eq, grid.key.trial, inc, {}, steady, stop));
        const auto& state = seed.state;
        for (unsigned i = 0; i < 2; ++i) {
            storage<PgTriple>(work, state.free_position.size(), 3);
            storage<PgTriple>(work, state.velocity.size(), 3);
        }
        const auto wing = take(
            moving_wing(trial.patch, grid, {grid.key, state.position, state.velocity, {1}},
                        {grid.key, state.velocity, state.velocity, {1}}, limits.mapping, stop));
        const auto attached = wing.value.contact->topology().attached();
        const auto width = attached.size();
        if (width != static_cast<std::uint64_t>(a.spanwise) + 1 ||
            eq.wake.size() != width * a.intervals)
            throw Code::StaleGeneration;
        storage<flow::BoundStrength>(work, seed.flow.rows.size());
        std::vector<flow::BoundStrength> gamma;
        gamma.reserve(seed.flow.rows.size());
        for (const auto& row : seed.flow.rows) {
            work.charge();
            gamma.push_back({row.station.face, {row.circulation, 0}});
        }
        storage<flow::MaterialPosition>(work, eq.wake.size());
        std::vector<flow::MaterialPosition> positions;
        positions.reserve(eq.wake.size());
        for (std::size_t epoch = 0; epoch < a.intervals; ++epoch)
            for (std::size_t j = 0; j < width; ++j) {
                work.charge();
                const auto& p = eq.wake[(a.intervals - 1 - epoch) * width + j];
                positions.push_back({{attached[j].point, {epoch}}, p.current});
            }
        // Static closure and endpoint condensation sum the same columns
        // in different orders. Repeat the original endpoint solve on the
        // unchanged geometry until the stored strengths recur exactly.
        storage<flow::MaterialPosition>(work, positions.size());
        auto next = positions;
        for (auto& p : next)
            ++p.id.epoch.value;
        flow::WakeGrowth::Owner wake;
        for (unsigned step = 0;; ++step) {
            if (execution)
                (void)take(execution->inspect(stop));
            wake = take(flow::WakeGrowth::steady_free(
                growth, {wing.value.contact, gamma, a.wind, {0}, growth.id, growth.input_revision},
                {a.intervals}, positions, limits.flow.growth, stop));
            if (!wake->transport_converged())
                throw Failure(Code::NonlinearUnconverged, "j1.steady.transport");
            const auto action = take(flow::solve_unsteady({wake,
                                                           wing.value.contact,
                                                           wing.value.kinematics,
                                                           wing.value.stations,
                                                           next,
                                                           {},
                                                           {wake->epoch().value + 1},
                                                           growth.id,
                                                           growth.input_revision,
                                                           a.wind,
                                                           a.origin,
                                                           model.air_density,
                                                           flow::FixedAge{a.intervals}},
                                                          limits.flow, stop));
            const auto updated = action.candidate->circulation();
            if (std::ranges::equal(gamma, updated, [&](const auto& x, const auto& y) {
                    work.charge();
                    return x.face == y.face && exact(x.gamma) == exact(y.gamma);
                }))
                break;
            if (step >= options.iterations)
                throw Failure(Code::NonlinearUnconverged, "j1.steady.circulation");
            if (execution) {
                const auto started = execution->begin_iteration(stop);
                if (!started)
                    throw started.error();
            }
            gamma.assign(updated.begin(), updated.end());
        }
        const Rational time = a.intervals * a.step;
        work.check(time);
        PlateHistory current{state.chart, time, state.free_position, state.velocity,
                             PlateOrigin::Physical};
        PlateHistory earlier = current;
        earlier.time -= a.step;
        if (execution)
            (void)take(execution->inspect(stop));
        return FrameBuilder::make(model, grid.key, std::move(wake), std::move(current),
                                  std::move(earlier), {}, work);
    });
}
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
                 const TransientLimits& limits, const std::stop_token& stop, TransientPoint* point,
                 const step_detail::MappedHistory* history, std::optional<flow::FixedAge> window,
                 std::optional<std::span<const flow::CirculationVariation>> original) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        check_model(model, limits, work);
        cap(limits.value, work);
        cap(limits.derivative, work);
        const auto epoch = FrameBuilder::verify(model, x, dx, work);
        const auto reuse = point && point->plate_.bound();
        if (reuse && (point->parent_ != x.parent || point->key_ != x.key))
            throw Failure(Code::StaleGeneration, "j1.point");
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
                                        x.wind,        x.origin,        model.air_density,
                                        window};
        storage<flow::InitialRate>(work, parent.initial().size());
        std::vector<flow::InitialRate> fixed;
        fixed.reserve(parent.initial().size());
        for (const auto& rate : parent.initial()) {
            work.charge();
            fixed.push_back({rate.face, {}});
        }
        flow::UnsteadyDirection direction{parent.wake(),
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
        if (original) {
            if (!window || history || original->size() != parent.wake()->circulation().size())
                throw Failure(Code::InvalidInput, "j1.original.circulation");
            direction.circulation = *original;
        }
        std::optional<PlateStencil> stencil;
        if (history) {
            direction.history = history->flow;
            direction.initial = history->initial;
            stencil.emplace(history->plate);
        }
        auto flow_point = point ? point->flow_ : flow::FixedTangentPoint{};
        auto flow_result = take(flow::linearize_unsteady(input, direction, limits.flow,
                                                         limits.tangent_residual_scale, stop,
                                                         point && window ? &flow_point : nullptr));
        auto loads = take(plate_forces(motion, flow_result, limits.mapping.actions, stop));
        auto f = assemble(chart, state.load, loads.value, limits.value, work, 0, &bound);
        auto df = assemble(chart, delta.load, loads.derivative, limits.derivative, work, 0, &bound);
        Bdf2Point pending;
        auto* retained = reuse ? &point->plate_ : &pending;
        auto structure_result = take(plate_bdf2(
            model.plate, x.time, {state.position, state.velocity, {chart.data().id, f.total}},
            {delta.position, delta.velocity, {chart.data().id, df.total}},
            {parent.current(), parent.earlier()}, stencil, limits.plate, stop, limits.projection,
            point ? retained : nullptr));
        if (limits.projection) {
            f.width = assemble(chart, state.load, loads.value, limits.value, work,
                               structure_result.internal_width, &bound)
                          .width;
            df.width = assemble(chart, delta.load, loads.derivative, limits.derivative, work,
                                structure_result.derivative_width, &bound)
                           .width;
        }
        const auto& endpoint = structure_result.value.endpoint;
        storage<PgTriple>(work, 2 * (endpoint.position.size() + endpoint.velocity.size()), 3);
        auto next = FrameBuilder::make(model, x.key, flow_result.value.candidate, endpoint,
                                       parent.current(), {}, work, x.parent);
        if (point && window)
            point->flow_ = std::move(flow_point);
        if (point && !reuse) {
            point->parent_ = x.parent;
            point->key_ = x.key;
            point->plate_ = std::move(pending);
        }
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

namespace {
PlateHistoryKey clock_key(const TransientModel& model, transfer::Key key, aero::ReleaseEpoch epoch,
                          Work& work) {
    if (!same(model.grid.key, key) || !epoch.value)
        throw Failure(Code::StaleGeneration, "j1.history_clock");
    Rational time = epoch.value * model.plate.step;
    work.check(time);
    return {
        {epoch.value}, std::move(time), epoch.value == 1 ? PlatePhase::First : PlatePhase::Regular};
}
PgTraceId parent_digest(const TransientModel& model, transfer::Key key, aero::ReleaseEpoch epoch,
                        const ParentHistory& bytes, Work& work) {
    const auto& trial = model.plate.trial;
    const auto& patch = trial.patch;
    const auto& blocks = trial.chart.equations().data().blocks;
    if (blocks.size() != 1 || blocks[0].physical != patch.physical ||
        blocks[0].basis != identity({patch.transform, patch.partition, patch.frame, {}, {}}, work))
        throw Failure(Code::StaleGeneration, "j1.history_basis");
    // Domain/version, endpoint identity, then length-delimited complete
    // blocks (including their individual checksums). Chart, dynamics
    // step, density and growth settings are already in the blocks.
    Identity id{work, {}};
    id.word(0x55564a3150520001ULL);
    id.word(key.model);
    id.word(key.generation);
    id.word(key.patch);
    id.word(key.basis);
    id.word(key.trial);
    id.word(epoch.value);
    id.word(model.grid.chordwise);
    id.word(model.grid.spanwise);
    id.word(std::bit_cast<std::uint64_t>(model.air_density));
    for (const auto* x : {&trial.material.young, &trial.material.poisson}) {
        if (!isfinite(*x))
            throw Failure(Code::Nonfinite, "j1.history_material");
        int exponent = 0;
        const auto fraction = frexp(*x, &exponent);
        id.word(static_cast<Size>(exponent));
        id.rational(Rational(fraction));
    }
    for (const auto* block : {&bytes.plate, &bytes.wake}) {
        id.word(block->size());
        std::span<const unsigned char> rest(*block);
        while (!rest.empty()) {
            const auto part = rest.first(std::min<std::size_t>(65536, rest.size()));
            work.charge(part.size());
            id.hash.update(part.data(), part.size());
            rest = rest.subspan(part.size());
        }
    }
    return digest(id);
}
bool same_bits(numeric::WordPair a, numeric::WordPair b) {
    return std::bit_cast<Size>(a.hi) == std::bit_cast<Size>(b.hi) &&
           std::bit_cast<Size>(a.lo) == std::bit_cast<Size>(b.lo);
}
bool matches(const PlateHistory& a, const PlateHistory& b) {
    return a.id == b.id && a.time == b.time && a.origin == b.origin && a.position == b.position &&
           a.velocity == b.velocity;
}
} // namespace

numeric::Result<ParentHistory> save_transient_parent(const TransientModel& model,
                                                     const TransientAction& action,
                                                     const TransientLimits& limits,
                                                     ParentHistoryLimits caps,
                                                     const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        check_model(model, limits, work);
        if (!action.parent || !action.candidate)
            throw Failure(Code::InvalidInput, "j1.history_owner");
        const auto& parent = *action.parent;
        const auto& next = *action.candidate;
        FrameBuilder::verify_model(model, parent);
        FrameBuilder::verify_model(model, next);
        const auto key = next.grid().key;
        const auto epoch = next.wake()->epoch();
        const auto clock = clock_key(model, key, epoch, work);
        if (!FrameBuilder::from_parent(next, action.parent) ||
            !same_bits(next.wake()->model().step, model.growth.step) ||
            !same_bits(next.wake()->model().radius, model.growth.radius) ||
            key != action.aerodynamic.key || parent.grid().key.trial == key.trial ||
            parent.wake() != action.flow.value.parent ||
            next.wake() != action.flow.value.candidate ||
            parent.wake()->epoch().value != epoch.value - 1 ||
            !matches(next.earlier(), parent.current()) ||
            !matches(next.current(), action.structure.value.endpoint))
            throw Failure(Code::StaleGeneration, "j1.history_owner");
        ParentHistory result;
        result.wake = take(flow::save_wake_history(*next.wake(), {key.generation},
                                                   {caps.wake_bytes, limits.flow.growth}, stop));
        result.plate =
            take(save_plate_history(model.plate, clock, action.structure.value,
                                    {parent.current(), parent.earlier()}, caps.plate, stop));
        result.digest = parent_digest(model, key, epoch, result, work);
        return result;
    });
}
numeric::Result<Owner>
restore_transient_parent(const TransientModel& model, transfer::Key key, aero::ReleaseEpoch epoch,
                         const ParentHistory& record, const TransientLimits& limits,
                         ParentHistoryLimits caps, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        check_model(model, limits, work);
        const auto clock = clock_key(model, key, epoch, work);
        if (record.plate.size() > caps.plate.payload_bytes || record.wake.size() > caps.wake_bytes)
            throw Failure(Code::ResourceExceeded, "j1.history_size");
        if (record.digest != parent_digest(model, key, epoch, record, work))
            throw Failure(Code::CheckpointCorrupt, "j1.history_pair");
        auto plate =
            take(restore_plate_history(model.plate, clock, record.plate, caps.plate, stop));
        const auto& trial = model.plate.trial;
        auto grid = model.grid;
        grid.key = key;
        const auto q = take(trial.chart.position({plate.current.id, plate.current.position},
                                                 limits.plate.chart, stop));
        storage<PgTriple>(work, q.size(), 3);
        const PgValues zero(q.size());
        const auto motion =
            take(moving_wing(trial.patch, grid, {key, q, plate.current.velocity, {1}},
                             {key, zero, zero, {1}}, limits.mapping, stop));
        auto wake = take(flow::restore_wake_history({model.growth, epoch, {key.generation}},
                                                    motion.value.contact, record.wake,
                                                    {caps.wake_bytes, limits.flow.growth}, stop));
        return FrameBuilder::make(model, key, std::move(wake), std::move(plate.current),
                                  std::move(plate.previous), {}, work);
    });
}
} // namespace uvlas::coupled::j1
