#include "coupled/free_age.hpp"
#include "coupled/pg_grid.hpp"
#include "coupled/static_newton.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>
namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace aero;
using numeric::Code;
using numeric::Failure;
using Q = Rational;
template <class T>
T take(numeric::Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
using grid::pack;
using grid::Variations;
using grid::Work;
using WakeTrial = std::optional<std::span<const AgePoint>>;
transfer::Prepared discretize(const PgGlobalPatch& patch, const PgValues& q, const Conditions& a,
                              const Limits& limits, Work& work, Variations* delta = nullptr,
                              WakeTrial wake = {}, std::span<const AgePoint> change = {}) {
    const std::uint64_t m = a.chordwise, n = a.spanwise;
    if (!a.intervals || a.step <= 0)
        throw Failure(Code::InvalidInput, "j1.step");
    const auto id = [&](std::uint64_t i, std::uint64_t j) { return PointId{i * (n + 1) + j}; };
    auto mesh = grid::build(
        patch, {a.key, a.chordwise, a.spanwise}, a.intervals,
        {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact}, work);
    const auto& rows = mesh.rows;
    if (q.size() != rows.columns)
        throw Failure(Code::InvalidInput, "j1.state.columns");
    const auto first = id(m + 1, 0).value;
    if (wake && (first > mesh.points.size() || wake->size() != mesh.points.size() - first))
        throw Failure(Code::InvalidInput, "j1.wake.size");
    if (delta) {
        if (wake && change.size() != wake->size())
            throw Failure(Code::InvalidInput, "j1.wake.direction");
        grid::propagate(*delta, mesh, limits.conversion, work);
        const auto attached = delta->points.size();
        for (std::uint64_t age = 0; age < a.intervals; ++age)
            for (std::uint64_t j = 0; j <= n; ++j) {
                work.tick();
                const auto offset = age * (n + 1) + j;
                if (wake && change[offset].id.value != attached + offset)
                    throw Failure(Code::InvalidInput, "j1.wake.direction.id");
                const auto variation =
                    wake ? change[offset].current : delta->points[attached - (n + 1) + j].location;
                delta->points.push_back({{attached + age * (n + 1) + j}, variation, {}});
            }
    }
    Q peak = 0;
    for (std::uint64_t j = 0; j <= n; ++j) {
        const auto p = id(m, j).value;

        PgTriple x{};
        for (std::size_t i = 0; i < q.size(); ++i) {
            work.tick();
            const auto& r = rows.shapes[p * q.size() + i].value;
            if (rows.geometry[p].g != 1)
                throw Failure(Code::Unsupported, "j1.curved");
            for (unsigned k = 0; k < 3; ++k)
                x[k] += (r.a + r.b) * q[i][k];
        }
        for (std::uint64_t age = 1; age <= a.intervals; ++age)
            for (unsigned k = 0; k < 3; ++k) {
                work.tick();
                auto& tail = mesh.points[id(m + age, j).value];
                const auto& r = rows.geometry[p].position[k];
                const Q advance = age * a.step * a.transport[k];
                if (wake) {
                    const auto index = id(m + age, j);
                    const auto& point = (*wake)[index.value - first];
                    if (point.id != index)
                        throw Failure(Code::InvalidInput, "j1.wake.id");
                    tail.current[k] = point.current[k];
                } else
                    tail.current[k] = pack(x[k] + advance, peak, limits.conversion.metres);
                tail.reference[k] = pack(r.a + r.b + advance, peak, limits.conversion.metres);
            }
    }
    const PgValues zero(q.size());
    auto prepared =
        take(transfer::prepare({a.key, rows, mesh.sites}, {a.key, q, zero, {1}}, mesh.input(),
                               limits.conversion, limits.contact, work.remaining, work.stop));
    prepared.error.metres = std::max(prepared.error.metres, peak);
    return prepared;
}
void reduce(Balance& out, const PgValues& internal,
            std::span<const aero::detail::GeneralizedLoad> forces, const PgSparseChart& chart,
            PgTraceLimits limits, Work& work, const Q& error = 0) {
    auto& balance = out.residual;
    balance = internal;
    if (forces.size() != 3 * balance.size())
        throw Failure(Code::InvalidInput, "j1.columns");
    out.applied_width.resize(balance.size());
    for (std::size_t i = 0; i < balance.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            work.tick();
            const auto& item = forces[3 * i + k];
            const auto& f = item.force;
            if (item.coordinate.value != 3 * i + k || f.exponent < -32768 || f.exponent > 32768)
                throw Failure(Code::PrecisionUnresolved, "j1.force");
            const boost::multiprecision::cpp_int power =
                boost::multiprecision::cpp_int(1) << static_cast<unsigned>(std::abs(f.exponent));
            const Q scale = f.exponent < 0 ? Q(1, power) : Q(power);
            balance[i][k] -= (Q(f.center.hi) + Q(f.center.lo)) * scale;
            out.applied_width[i][k] = Q(f.radius) * scale + error;
        }
    const auto id = chart.data().id;
    out.dual = take(chart.transpose({id, balance}, limits, work.stop));
    // All three Cartesian components share one linear chart.
    PgValues basis(out.dual.free_force.size());
    out.free_width.resize(basis.size());
    for (std::size_t j = 0; j < basis.size(); ++j) {
        work.tick();
        basis[j][0] = 1;
        const auto column = take(chart.tangent({id, basis}, limits, work.stop));
        basis[j][0] = 0;
        for (std::size_t i = 0; i < balance.size(); ++i)
            if (column[i][0] != 0)
                for (unsigned k = 0; k < 3; ++k)
                    out.free_width[j][k] += abs(column[i][0]) * out.applied_width[i][k];
    }
}
aero::detail::WingTangent wing_derivative(const shell::PlateTrial& trial, const PgValues& position,
                                          const Conditions& a, const TangentLimits& budget,
                                          Work& work, Variations& v,
                                          aero::detail::CirculationMode circulation,
                                          transfer::Widths& conversion, WakeTrial wake = {},
                                          std::span<const AgePoint> change = {},
                                          const aero::Position& delta_wind = {}) {
    const auto& limits = budget.value;
    const auto& stop = work.stop;

    auto prepared = discretize(trial.patch, position, a, limits, work, &v, wake, change);
    conversion = prepared.error;

    const aero::detail::WingInput input{
        prepared.contact, prepared.kinematics, prepared.stations, {}, a.wind,
        a.origin,         a.core_radius,       a.density};
    const aero::detail::WingDirection delta{
        prepared.contact, prepared.kinematics, v.points, v.stations, delta_wind, {}, {}, {},
        circulation};
    return take(aero::detail::linearize_wing(
        input, delta, {limits.wing, budget.induction, budget.residual_scale, budget.output_width},
        stop));
}
numeric::Result<Candidate> evaluate_impl(WakeTrial wake, const structure::shell::PlateTrial& trial,
                                         structure::PgChartInput position, const Conditions& a,
                                         const Limits& limits, const std::stop_token& stop) noexcept
    try {
    Work work{limits.actions, stop};
    work.tick();
    Candidate out{};
    out.key = a.key;
    const PgValues zero(trial.chart.data().free_columns.size());
    out.structure_action = take(structure::shell::plate_action(
        trial, position, {trial.chart.data().id, zero}, {}, limits.plate, stop));
    auto prepared =
        discretize(trial.patch, out.structure_action.position, a, limits, work, nullptr, wake);
    out.conversion = prepared.error;
    out.wing = take(aero::detail::solve_wing({prepared.contact,
                                              prepared.kinematics,
                                              prepared.stations,
                                              {},
                                              a.wind,
                                              a.origin,
                                              a.core_radius,
                                              a.density},
                                             limits.wing, stop));
    reduce(out, out.structure_action.residual.internal, out.wing.generalized, trial.chart,
           limits.plate.chart, work);
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.arithmetic"));
}

} // namespace
numeric::Result<Candidate> evaluate(const structure::shell::PlateTrial& trial,
                                    structure::PgChartInput position, const Conditions& a,
                                    const Limits& limits, const std::stop_token& stop) noexcept {
    return evaluate_impl({}, trial, position, a, limits, stop);
}
numeric::Result<std::vector<AgePoint>> seed_free(const structure::shell::PlateTrial& trial,
                                                 structure::PgChartInput seed, const Conditions& a,
                                                 const Limits& limits,
                                                 const std::stop_token& stop) noexcept try {
    Work work{limits.actions, stop};
    work.tick();
    const auto position = take(trial.chart.position(seed, limits.plate.chart, stop));
    const auto prepared = discretize(trial.patch, position, a, limits, work);
    const auto all = prepared.contact->topology().input().points;
    const auto size = std::uint64_t(a.intervals) * (std::uint64_t(a.spanwise) + 1);
    if (size > all.size() || size > limits.bytes / sizeof(AgePoint))
        throw Failure(Code::ResourceExceeded, "j1.seed");
    std::vector<AgePoint> out;
    out.reserve(size);
    for (const auto& p : all.last(size)) {
        work.tick();
        out.push_back({p.id, p.current});
    }
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.seed"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.seed"));
}
numeric::Result<FreeCandidate> evaluate_free(const structure::shell::PlateTrial& trial,
                                             structure::PgChartInput position, const Conditions& a,
                                             std::span<const AgePoint> wake,
                                             const TangentLimits& limits,
                                             const std::stop_token& stop) noexcept {
    auto base = evaluate_impl(wake, trial, position, a, limits.value, stop);
    if (!base)
        return std::unexpected(base.error());
    auto age = free_age_balance(base->wing, a, limits, stop);
    if (!age)
        return std::unexpected(age.error());
    return FreeCandidate{std::move(*base), std::move(*age)};
}

namespace {
numeric::Result<Linearization>
linearize_impl(WakeTrial wake, std::span<const AgePoint> change, AgeBalance* age,
               const structure::shell::PlateTrial& trial, structure::PgChartInput position,
               Direction direction, const Conditions& a, const TangentLimits& budget,
               const std::stop_token& stop, const aero::Position& delta_wind) noexcept try {
    const auto& limits = budget.value;
    Work work{limits.actions, stop};
    work.tick();
    Linearization out{};
    auto& base = out.value;
    base.key = a.key;
    base.structure_action = take(
        structure::shell::plate_action(trial, position, direction.free, {}, limits.plate, stop));
    Variations v{base.structure_action.direction, {}, {}, {}};
    auto response =
        wing_derivative(trial, base.structure_action.position, a, budget, work, v,
                        direction.circulation, base.conversion, wake, change, delta_wind);
    if (age)
        *age = take(detail::age_action(response.value, a, budget, v.points, response.rows, stop,
                                       delta_wind));
    out.direction_error = v.error;
    base.wing = std::move(response.value);
    out.rows = std::move(response.rows);
    out.force = response.force;
    out.moment = response.moment;
    reduce(base, base.structure_action.residual.internal, base.wing.generalized, trial.chart,
           limits.plate.chart, work);
    reduce(out.derivative, base.structure_action.linearized.internal, response.generalized,
           trial.chart, limits.plate.chart, work);
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.tangent.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.tangent.arithmetic"));
}

} // namespace
numeric::Result<Linearization> linearize(const structure::shell::PlateTrial& trial,
                                         structure::PgChartInput position, Direction direction,
                                         const Conditions& a, const TangentLimits& budget,
                                         const std::stop_token& stop) noexcept {
    return linearize_impl({}, {}, nullptr, trial, position, direction, a, budget, stop, {});
}
numeric::Result<FreeAction> linearize_free(const structure::shell::PlateTrial& trial,
                                           structure::PgChartInput position, Direction direction,
                                           const Conditions& a, std::span<const AgePoint> wake,
                                           std::span<const AgePoint> change,
                                           const TangentLimits& budget, const std::stop_token& stop,
                                           const aero::Position& delta_wind) noexcept {
    AgeBalance age{};
    auto result =
        linearize_impl(wake, change, &age, trial, position, direction, a, budget, stop, delta_wind);
    if (!result)
        return std::unexpected(result.error());
    return FreeAction{std::move(*result), std::move(age)};
}
numeric::Result<State> detail::projected_trial(const shell::PlateTrial& trial, PgChartInput free,
                                               const shell::PlateStiffness& full, PgTraceId id,
                                               const Conditions& a, const NewtonLimits& budget,
                                               const std::stop_token& stop, WakeTrial wake,
                                               bool retain_applied) noexcept try {
    const auto& limits = budget.tangent.value;
    Work work{limits.actions, stop};
    State out{};
    out.key = a.key;
    out.position = take(trial.chart.position(free, limits.plate.chart, stop));
    const auto matrix = take(full.assemble({id, out.position}, budget.assembly, stop));
    PgValues internal(out.position.size());
    for (std::size_t i = 0; i < internal.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            internal[i][k] = matrix.force[3 * i + k] * matrix.scale;
    // At fixed geometry and circulation each steady load is exactly
    // homogeneous of degree one in density. Evaluate D_rho F[rho] = F
    // using the same enclosed P1 edge and transpose operations as the
    // Newton action. No differencing or binary64 load projection.
    const PgValues zero(out.position.size());
    Variations v{zero, {}, {}, {}};
    std::vector<AgePoint> fixed_wake;
    if (wake) {
        if (wake->size() > limits.bytes / sizeof(AgePoint))
            throw Failure(Code::ResourceExceeded, "j1.wake");
        fixed_wake.reserve(wake->size());
        for (const auto& x : *wake)
            fixed_wake.push_back({x.id, {}});
    }
    auto prepared = discretize(trial.patch, out.position, a, limits, work, &v, wake, fixed_wake);
    out.conversion = prepared.error;
    const aero::detail::WingInput input{
        prepared.contact, prepared.kinematics, prepared.stations, {}, a.wind,
        a.origin,         a.core_radius,       a.density};
    std::vector<aero::detail::CirculationVariation> fixed;
    for (const auto& station : prepared.stations)
        fixed.push_back({station.face, {}});
    const aero::detail::WingDirection density{
        prepared.contact,
        prepared.kinematics,
        v.points,
        v.stations,
        {},
        {},
        {},
        {a.density, 0},
        std::span<const aero::detail::CirculationVariation>(fixed)};
    auto load = take(
        aero::detail::linearize_wing(input, density,
                                     {limits.wing, budget.tangent.induction,
                                      budget.tangent.residual_scale, budget.tangent.output_width},
                                     stop));
    out.induction = load.induction;
    out.wing = std::move(load.value);
    for (std::size_t i = 0; i < load.edges.size(); ++i)
        out.wing.edges.at(i).force = load.edges[i].force;
    out.wing.vertices = std::move(load.vertices);
    out.wing.generalized = std::move(load.generalized);
    out.wing.force = load.force;
    out.wing.moment = load.moment;
    out.wing.power = load.power;
    reduce(out, internal, out.wing.generalized, trial.chart, limits.plate.chart, work,
           matrix.force_error);
    if (budget.criteria || retain_applied) {
        for (std::size_t i = 0; i < internal.size(); ++i)
            for (unsigned k = 0; k < 3; ++k) {
                work.tick();
                internal[i][k] -= out.residual[i][k];
            }
        out.applied =
            take(trial.chart.transpose({trial.chart.data().id, internal}, limits.plate.chart, stop))
                .free_force;
    }
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.project.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.project.arithmetic"));
}
numeric::Result<Balance> detail::aerodynamic_action(
    const structure::shell::PlateTrial& trial, const structure::PgValues& position,
    structure::PgChartInput increment, const Conditions& a, const TangentLimits& budget,
    const std::stop_token& stop, WakeTrial wake, std::span<const AgePoint> change, AgeBalance* age,
    const aero::Position& delta_wind) noexcept try {
    Work work{budget.value.actions, stop};
    auto dq = take(trial.chart.tangent(increment, budget.value.plate.chart, stop));
    Variations v{dq, {}, {}, {}};
    transfer::Widths conversion{};
    auto response =
        wing_derivative(trial, position, a, budget, work, v, aero::detail::EliminateCirculation{},
                        conversion, wake, change, delta_wind);
    if (age)
        *age = take(detail::age_action(response.value, a, budget, v.points, response.rows, stop,
                                       delta_wind));
    Balance out{};
    reduce(out, PgValues(dq.size()), response.generalized, trial.chart, budget.value.plate.chart,
           work);
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.air.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.air.arithmetic"));
}
} // namespace uvlas::coupled::j1
