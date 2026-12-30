#include "coupled/initial_j1.hpp"

#include "aero/p1_meter.hpp"
#include "coupled/fixed_start.hpp"
#include "coupled/force_assembly.hpp"
#include "coupled/initial_mass.hpp"
#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <utility>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::chart_detail;
using namespace structure::shell;
using numeric::Code;
using numeric::Failure;
using Index = Eigen::Index;
namespace flow = aero::detail;
namespace p1 = flow::p1;
using Triple = PgTriple;
template <class T>
T take(numeric::Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
Index idx(std::size_t i) {
    return static_cast<Index>(i);
}
Q exact(numeric::WordPair w) {
    if (!std::isfinite(w.hi) || !std::isfinite(w.lo))
        throw Code::Nonfinite;
    return Q(w.hi) + Q(w.lo);
}
Triple values(aero::Position p) {
    return {exact(p[0]), exact(p[1]), exact(p[2])};
}
double scalar(const Q& x) {
    const auto y = x.convert_to<double>();
    if (!std::isfinite(y) || (x != 0 && y == 0))
        throw Code::PrecisionUnresolved;
    return y;
}
Triple subtract(const Triple& x, const Triple& y) {
    return {x[0] - y[0], x[1] - y[1], x[2] - y[2]};
}
Triple cross(const Triple& x, const Triple& y) {
    return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
Q dot(const Triple& x, const Triple& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}
struct Equation {
    Q squared, speed, direct, direct_width;
    PgValues b, h;
    std::vector<Q> a, width;
};
void compatible(const Q& value, const Q& squared, double scale, Code code) {
    const Q tolerance = Q(1e-11) * Q(scale);
    if (value * value > squared * tolerance * tolerance)
        throw Failure(code, "j1.initial.flow");
}
void coefficient(Equation& eq, const flow::P1Enclosure& v, std::size_t j, const Q& factor) {
    if (!std::isfinite(v.radius) || v.radius < 0 || v.exponent < -32768 || v.exponent > 32768)
        throw Code::PrecisionUnresolved;
    const boost::multiprecision::cpp_int power = boost::multiprecision::cpp_int(1)
                                                 << static_cast<unsigned>(std::abs(v.exponent));
    const Q scale = factor * (v.exponent < 0 ? Q(1, power) : Q(power));
    eq.a.at(j) += scale * exact(v.center);
    eq.width.at(j) += abs(scale) * Q(v.radius);
}
// Use an unnormalized normal for exact replay. In the fixed-age case only
// the attached strength derivative enters the implicit matrix.
std::vector<Equation> equations(const TransientModel& model, const InitialForcing& initial,
                                const MovingWing& wing, const InitialLimits& limits,
                                flow::P1Usage& usage, Work& w,
                                const InheritedFlow* fixed = nullptr) {
    const auto& config = limits.transient;
    const auto& info = config.mapping;
    grid::Work work{info.actions, w.stop};
    const auto mesh = grid::build(model.plate.trial.patch, model.grid, 0, info, work);
    const auto& base = wing.value;
    const auto& top = base.contact->topology();
    const auto raw = top.input();
    const auto m = raw.faces.size(), n = mesh.rows.columns;
    storage<Equation>(w, m, 4);
    storage<PgTriple>(w, 2 * n * m, 3);
    storage<Q>(w, 2 * m * m, 1);
    const auto queries =
        3 * m + (model.growth.transport == flow::Transport::Free ? top.attached().size() : 0);
    const auto* age = fixed ? &fixed->fixed_age.value() : nullptr;
    const auto wake =
        age ? fixed->wing.contact->topology().facets().size() - top.facets().size() : 0;
    usage.reservation = take(flow::plan_p1(top.facets().size(), wake, queries));
    p1::admit(usage.reservation, config.flow.growth.scatter.local.budget);
    std::vector<flow::FaceTrace> traces;
    std::vector<flow::Strength> strengths;
    std::vector<flow::Motion> motions;
    for (std::size_t i = 0; i < m; ++i) {
        if (raw.faces[i].id.value != i)
            throw Code::StaleGeneration;
        traces.push_back({{i}, flow::BoundColumn{{{i}, 1}}});
        strengths.push_back({{i}, {}, {}});
    }
    for (const auto& p : raw.points)
        motions.push_back({p.id, {}});
    std::vector<Equation> rows(m);
    for (std::size_t i = 0; i < m; ++i) {
        w.charge();
        const auto& st = base.stations[i];
        const auto& rate = wing.stations[i];
        const auto c = values(st.chord_tangent), s = values(st.span_tangent);
        const auto normal = cross(c, s);
        const auto u = subtract(values(initial.wind), values(st.surface_velocity));
        auto& eq = rows[i];
        eq.squared = dot(normal, normal);
        if (eq.squared <= 0)
            throw Code::GeometryInvalid;
        eq.speed = dot(normal, u);
        Triple dn = cross(values(rate.chord_tangent), s);
        const auto ds = cross(c, values(rate.span_tangent));
        for (unsigned k = 0; k < 3; ++k)
            dn[k] += ds[k];
        const Q projection = dot(normal, dn) / eq.squared;
        for (unsigned k = 0; k < 3; ++k)
            dn[k] -= normal[k] * projection;
        eq.direct = dot(normal, values(initial.wind_rate)) + dot(dn, u);
        Q speed_width = 0;
        bool need_primal = true;
        eq.a.resize(m);
        eq.width.resize(m);
        eq.b.resize(n);
        eq.h.resize(n);
        const auto site = raw.points.size() + i;
        if (mesh.sites.at(site).kind != transfer::Kind::Collocation || mesh.sites[site].id != i)
            throw Code::StaleGeneration;
        for (std::size_t j = 0; j < n; ++j) {
            const auto& N = mesh.rows.shapes.at(site * n + j).value;
            add(eq.b[j], normal, -(N.a + N.b), w);
        }
        for (unsigned k = 0; k < 3; ++k) {
            if (normal[k] == 0)
                continue;
            flow::ScatterInput query{fixed ? fixed->wing.contact : base.contact,
                                     {3 * i + k},
                                     flow::FreePoint{st.location},
                                     model.growth.radius,
                                     traces,
                                     strengths,
                                     motions,
                                     aero::Position{},
                                     flow::FixedRadius{},
                                     {}};
            if (age) {
                query.faces = age->traces;
                query.strengths = age->strengths;
                query.motions = age->motions;
                query.free_direction = st.surface_velocity;
            }
            query.station = flow::MappedStation{st.face, config.flow.probe_steps};
            query.dual[k].real = {1, 0};
            const auto response = take(flow::scatter_p1(query, config.flow.growth.scatter, w.stop));
            p1::combine(usage, response.usage);
            if (age && need_primal) {
                need_primal = false;
                for (unsigned axis = 0; axis < 3; ++axis) {
                    const auto [v, dv] = grid::read(response.velocity[axis].real);
                    const auto [j, dj] = grid::read(response.jvp[axis].real);
                    eq.speed += normal[axis] * v;
                    speed_width += abs(normal[axis]) * dv;
                    eq.direct += dn[axis] * v + normal[axis] * j;
                    eq.direct_width += abs(dn[axis]) * dv + abs(normal[axis]) * dj;
                }
            }
            if (response.strengths.size() != (age ? age->strengths.size() : m))
                throw Code::StaleGeneration;
            for (const auto& column : response.strengths) {
                if (age && column.id.value >= m)
                    continue;
                coefficient(eq, column.gradient.real, column.id.value, normal[k]);
                w.check(eq.a.at(column.id.value));
                w.check(eq.width.at(column.id.value));
            }
        }
        w.check(eq.direct);
        w.check(eq.direct_width);
        w.check(eq.speed);
        w.check(eq.squared);
        if (abs(eq.speed) > speed_width)
            compatible(abs(eq.speed) - speed_width, eq.squared, limits.scales.flow,
                       Code::InvalidInput);
        compatible(abs(eq.speed) + speed_width, eq.squared, limits.scales.flow,
                   Code::PrecisionUnresolved);
    }
    // The same oriented split and one-third vertex rule as at later
    // endpoints, contracted with the full conditioned PG basis.
    for (const auto& f : top.facets()) {
        const auto vertex = [&](unsigned i) {
            return values(raw.points[f.vertices[i].value].current);
        };
        const auto a = vertex(0);
        const auto area2 = cross(subtract(vertex(1), a), subtract(vertex(2), a));
        for (const auto v : f.vertices)
            for (std::size_t j = 0; j < n; ++j) {
                const auto& N = mesh.rows.shapes.at(v.value * n + j).value;
                add(rows.at(f.face.value).h[j], area2, Q(model.air_density) * (N.a + N.b) / 6, w);
            }
    }
    return rows;
}
Vector repeated(Index n, double x) {
    return Vector::Constant(n, x);
}
Vector candidate_rates(const TransientModel& model, initial::Mass& mass,
                       const std::vector<Equation>& rows, const PgValues& applied,
                       const InitialLimits& limits, Work& w, const InheritedFlow* fixed = nullptr) {
    const auto n = mass.cartesian.rows(), m = idx(rows.size()), c = mass.constraint.rows();
    const auto& s = limits.scales;
    StartupBlock b{};
    b.mass = std::move(mass.cartesian);
    b.constraint = std::move(mass.constraint);
    b.bound.resize(m, m);
    b.noncirculatory.resize(n, m);
    b.velocity_derivative.resize(m, n);
    b.applied.resize(n);
    b.direct.resize(m);
    b.nonpenetration.resize(m);
    b.circulation = Vector::Zero(m);
    // The exact chart already checked the position and velocity constraints.
    b.position_error = Vector::Zero(c);
    b.velocity_error = Vector::Zero(c);
    b.constraint_rhs = Vector::Zero(c);
    for (std::size_t i = 0; i < applied.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            b.applied[idx(3 * i + k)] = scalar(applied[i][k]);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        w.charge();
        const auto& eq = rows[i];
        const auto length = std::sqrt(scalar(eq.squared));
        b.direct[idx(i)] = scalar(eq.direct) / length;
        b.nonpenetration[idx(i)] = scalar(eq.speed) / length;
        for (std::size_t j = 0; j < rows.size(); ++j)
            b.bound(idx(i), idx(j)) = scalar(eq.a[j]) / length;
        for (std::size_t j = 0; j < applied.size(); ++j)
            for (unsigned k = 0; k < 3; ++k) {
                b.noncirculatory(idx(3 * j + k), idx(i)) = scalar(eq.h[j][k]);
                b.velocity_derivative(idx(i), idx(3 * j + k)) = scalar(eq.b[j][k]) / length;
            }
    }
    const Scales scales{repeated(n, s.force), repeated(m, s.flow_rate), repeated(c, s.acceleration),
                        repeated(m, s.flow),  repeated(c, s.length),    repeated(c, s.velocity)};
    if (fixed) {
        for (std::size_t i = 0; i < rows.size(); ++i)
            b.circulation[idx(i)] = fixed->flow.rows.at(i).circulation;
        return take(initial::solve_fixed_block(b, scales, limits.linear, w.stop)).circulation_rate;
    }
    const Transport motion = model.growth.transport == flow::Transport::Free
                                 ? Transport{Free{}}
                                 : Transport{Prescribed{}};
    return take(solve_startup(b, scales, EmptyWake{}, motion, limits.linear, w.stop))
        .circulation_rate;
}
void verify(auto& out, const std::vector<Equation>& equations, const PgValues& acceleration,
            const Vector& rates, const InitialLimits& limits, Work& work) {
    for (const auto& eq : equations) {
        Q r = eq.direct, err = eq.direct_width;
        for (std::size_t j = 0; j < acceleration.size(); ++j) {
            work.charge();
            r += dot(eq.b[j], acceleration[j]);
        }
        for (std::size_t j = 0; j < equations.size(); ++j) {
            work.charge();
            const Q rate(rates[idx(j)]);
            r += rate * eq.a[j];
            err += abs(rate) * eq.width[j];
        }
        work.check(r);
        work.check(err);
        compatible(abs(r) + err, eq.squared, limits.scales.flow_rate, Code::LinearUnconverged);
        out.flow_residual.push_back(std::move(r));
        out.flow_radius.push_back(std::move(err));
    }
}
template <class Output>
Output initialize(const TransientModel& model, const InitialForcing& input,
                  const InitialLimits& limits, const std::stop_token& stop, Output out,
                  const Limits* steady = nullptr) {
    const InheritedFlow* fixed = nullptr;
    if constexpr (std::is_same_v<Output, FixedStart>)
        fixed = &out.inherited;
    Work work{limits.work, stop};
    work.charge();
    const auto& trial = model.plate.trial;
    const auto& config = limits.transient;
    const auto& chart = trial.chart;
    const auto id = chart.data().id;
    const auto& s = limits.scales;
    for (const double scale :
         {s.force, s.flow_rate, s.acceleration, s.flow, s.length, s.velocity, model.air_density})
        if (!std::isfinite(scale) || scale <= 0)
            throw Code::InvalidInput;
    if (!model.grid.chordwise || !model.grid.spanwise || exact(model.growth.radius) <= 0 ||
        model.plate.step <= 0 || model.plate.step != exact(model.growth.step) ||
        model.grid.key.model != model.growth.id.value ||
        (model.growth.transport != flow::Transport::Free &&
         model.growth.transport != flow::Transport::Prescribed))
        throw Code::InvalidInput;
    const auto m = static_cast<std::uint64_t>(model.grid.chordwise) * model.grid.spanwise;
    const auto n = static_cast<std::size_t>(chart.equations().data().columns);
    const auto size = 3 * (n + chart.data().pivots.size());
    if (limits.linear.max_unknowns <= 0 || std::cmp_greater(m, limits.linear.max_unknowns) ||
        size > static_cast<std::uint64_t>(limits.linear.max_unknowns) - m ||
        m > config.flow.max_panels ||
        m + size > limits.work.bytes / sizeof(double) / (m + size) / 3)
        throw Code::ResourceExceeded;
    storage<double>(work, 3 * (size + m) * (size + m));
    storage<PgTriple>(work, 5 * n, 3);
    validate(input.structure.load, id, n, work);
    const auto& state = input.structure;
    const auto value =
        take(plate_action(trial, state.position, state.velocity, {}, config.plate, stop));
    const auto& velocity = value.direction;
    const PgValues zero(n);
    const auto key = model.grid.key;
    const auto wing =
        take(moving_wing(trial.patch, model.grid, {key, value.position, velocity, {1}},
                         {key, velocity, zero, {1}}, config.mapping, stop));

    const auto rows = equations(model, input, wing, limits, out.usage, work, fixed);
    auto mass = take(initial::assemble_mass(model.plate, limits.linear, limits.work, stop));
    if constexpr (std::is_same_v<Output, FixedStart>) {
        force_detail::cap(config.value, work);
        if (value.position != fixed->state.position || velocity != fixed->state.velocity)
            throw Code::StaleGeneration;
        const auto& prepared = fixed->wing;
        const auto& a = fixed->conditions;
        auto loads = take(flow::retained_loads({prepared.contact,
                                                prepared.kinematics,
                                                prepared.stations,
                                                {},
                                                a.wind,
                                                a.origin,
                                                a.core_radius,
                                                a.density},
                                               fixed->flow.rows, steady->wing, stop));
        if (loads.generalized.size() != 3 * n)
            throw Code::StaleGeneration;
        storage<PgTriple>(work, 2 * n, 3);
        PlateForces air{PgValues(n), PgValues(n)};
        // A packed Jacobian coefficient can perturb every generalized
        // force on the same axis, including entries rounded to zero.
        PgTriple correction{};
        for (const auto& vertex : loads.vertices)
            for (unsigned k = 0; k < 3; ++k) {
                const auto [value_at_vertex, radius] = grid::read(vertex.force[k]);
                correction[k] += (abs(value_at_vertex) + radius) * prepared.error.coefficient;
                work.check(correction[k]);
            }
        for (std::size_t i = 0; i < loads.generalized.size(); ++i) {
            work.charge();
            const auto& f = loads.generalized[i];
            if (f.coordinate.value != i)
                throw Code::StaleGeneration;
            const auto [center, width] = grid::read(f.force);
            air.force[i / 3][i % 3] = center;
            air.width[i / 3][i % 3] = width + correction[i % 3];
        }
        // Recovery balances the retained force center exactly. Its
        // uncertainty must also fit the original startup force tolerance.
        const Q tolerance = Q(s.force) / 10000000000LL;
        const ForceCaps caps{std::min(config.value.original, tolerance), config.value.reduced};
        out.total_force =
            force_detail::assemble(chart, state.load, air, caps, work, 0, &config.plate.chart)
                .total;
        out.circulatory_radius = std::move(air.width);
    } else
        out.total_force.assign(state.load.values.begin(), state.load.values.end());
    auto net = out.total_force;
    for (std::size_t i = 0; i < n; ++i)
        add(net[i], value.residual.internal[i], -1, work);
    const auto rates = candidate_rates(model, mass, rows, net, limits, work, fixed);
    std::vector<flow::BoundStrength> gamma;
    std::vector<flow::InitialRate> derivative;
    for (std::size_t j = 0; j < rows.size(); ++j) {
        const auto rate = rates[idx(j)];
        if constexpr (std::is_same_v<Output, InitialSolution>)
            gamma.push_back({{j}, {}});
        derivative.push_back({{j}, {rate, 0}});
        for (std::size_t i = 0; i < n; ++i) {
            add(net[i], rows[j].h[i], Q(rate), work);
            add(out.total_force[i], rows[j].h[i], Q(rate), work);
        }
    }
    const auto acceleration =
        take(initial::equilibrate(model.plate, std::move(mass), {id, net}, limits.work, stop));
    verify(out, rows, acceleration, rates, limits, work);
    const PlateEndpoint total{state.position, state.velocity, {id, out.total_force}};
    out.plate = take(plate_start(model.plate, 0, total, {id, acceleration}, config.plate, stop));
    if constexpr (std::is_same_v<Output, InitialSolution>) {
        const InitialFrame init{total, {id, acceleration}, gamma, derivative, input.wind};
        out.parent = take(start_transient(model, init, config, stop));
        p1::combine(out.usage, out.parent->wake()->usage());
    } else
        out.rates = std::move(derivative);
    return out;
}
} // namespace
numeric::Result<InitialSolution> initialize_empty(const TransientModel& model,
                                                  const InitialForcing& input,
                                                  const InitialLimits& limits,
                                                  const std::stop_token& stop) noexcept {
    return attempt([&] { return initialize(model, input, limits, stop, InitialSolution{}); });
}
numeric::Result<FixedStart> initialize_fixed(const TransientModel& model, const Equilibrium& eq,
                                             std::span<const PgPatchIncrement> fields,
                                             std::span<const PgInitialPoint> points,
                                             PgChartInput external, aero::Position wind_rate,
                                             const Limits& steady, const InitialLimits& limits,
                                             const std::stop_token& stop) noexcept {
    return attempt([&] {
        const auto& a = eq.conditions;
        auto key = a.key;
        key.trial = model.grid.key.trial;
        if (key != model.grid.key || model.grid.chordwise != a.chordwise ||
            model.grid.spanwise != a.spanwise || model.air_density != a.density ||
            model.plate.step != a.step || exact(model.growth.radius) != exact(a.core_radius))
            throw Code::StaleGeneration;
        if (model.growth.transport != flow::Transport::Prescribed || a.intervals < 2)
            throw Code::InvalidInput;
        // Each age row retains three coordinates per vertex and one strength per strip.
        const auto entries_per_row = 4 * static_cast<std::uint64_t>(a.spanwise) + 3;
        if (limits.linear.max_transport_entries < 0 ||
            entries_per_row >
                static_cast<std::uint64_t>(limits.linear.max_transport_entries) / a.intervals)
            throw Code::ResourceExceeded;
        FixedStart out{};
        out.inherited = take(
            inherit_prescribed(model.plate.trial, eq, key.trial, fields, points, steady, stop));
        const auto& state = out.inherited.state;
        const InitialForcing input{
            {{state.chart, state.free_position}, {state.chart, state.free_velocity}, external},
            a.wind,
            wind_rate};
        return initialize(model, input, limits, stop, std::move(out), &steady);
    });
}
} // namespace uvlas::coupled::j1
