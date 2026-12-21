#include "coupled/static_newton.hpp"

#include <algorithm>
#include <cmath>
#include <map>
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
struct Work {
    std::uint64_t remaining;
    const std::stop_token& stop;
    void tick() {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "j1.cancel");
        if (!remaining)
            throw Failure(Code::ResourceExceeded, "j1.actions");
        --remaining;
    }
};
PgSample locate(const PgPartition& patch, const Q& s, const Q& t, Work& work) {
    for (const auto& triangle : patch.data().volumes) {
        work.tick();
        const auto& [a, b, c] = triangle.vertices;
        const Q d = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
        if (d <= 0)
            throw Failure(Code::GeometryInvalid, "j1.triangle");
        const Q u = ((s - a.s) * (c.t - a.t) - (t - a.t) * (c.s - a.s)) / d;
        const Q v = ((t - a.t) * (b.s - a.s) - (s - a.s) * (b.t - a.t)) / d;
        if (u >= 0 && v >= 0 && u + v <= 1)
            return {triangle, {u, v, Q(1, 2)}};
    }
    throw Failure(Code::GeometryInvalid, "j1.outside");
}
numeric::WordPair pack(const Q& x, Q& peak, const Q& limit) {
    const double a = x.convert_to<double>();
    if (!std::isfinite(a))
        throw Failure(Code::PrecisionUnresolved, "j1.wake");
    const Q rem = x - Q(a);
    const double b = rem.convert_to<double>();
    if (!std::isfinite(b))
        throw Failure(Code::PrecisionUnresolved, "j1.wake");
    const Q gap = abs(rem - Q(b));
    if (gap > limit)
        throw Failure(Code::PrecisionUnresolved, "j1.wake_width");
    peak = std::max(peak, gap);
    return {a, b};
}
struct Variations {
    const PgValues& direction;
    std::vector<aero::detail::PointVariation> points;
    std::vector<aero::detail::Station> stations;
    transfer::Widths error;
};
void propagate(Variations& delta, const PgSamples& rows, std::span<const transfer::Site> sites,
               std::uint64_t span, const transfer::Widths& width, Work& work) {
    for (std::size_t p = 0; p < sites.size(); ++p) {
        const auto& geo = rows.geometry[p];
        if (geo.g != 1)
            throw Failure(Code::Unsupported, "j1.tangent.curved");
        const auto real = [](const PgRadical& x) -> Q { return x.a + x.b; };
        PgTriple position{}, chord{}, lateral{};
        for (std::size_t i = 0; i < rows.columns; ++i) {
            work.tick();
            const auto& shape = rows.shapes[p * rows.columns + i];
            const Q w = real(shape.value);
            Q dc{}, ds{};
            if (sites[p].kind == transfer::Kind::Collocation) {
                for (unsigned j = 0; j < 3; ++j) {
                    const Q g = real(shape.gradient[j]);
                    dc -= g * real(geo.jacobian[j][1]);
                    ds += g * real(geo.jacobian[j][0]);
                }
            }
            for (unsigned j = 0; j < 3; ++j) {
                const auto& v = delta.direction[i][j];
                position[j] += w * v;
                chord[j] += dc * v;
                lateral[j] += ds * v;
            }
        }
        aero::detail::Station st{{sites[p].id}, {}, {}, {}, {}};
        for (unsigned j = 0; j < 3; ++j) {
            st.location[j] = pack(position[j], delta.error.metres, width.metres);
            st.chord_tangent[j] = pack(chord[j], delta.error.tangent, width.tangent);
            st.span_tangent[j] = pack(lateral[j], delta.error.tangent, width.tangent);
        }
        if (sites[p].kind == transfer::Kind::Vertex)
            delta.points.push_back({{sites[p].id}, st.location, {}});
        else
            delta.stations.push_back(st);
    }
    const auto attached = delta.points.size();
    for (std::uint64_t j = 0; j <= span; ++j) {
        const auto variation = delta.points[attached - (span + 1) + j].location;
        delta.points.push_back({{attached + j}, variation, {}});
    }
}
transfer::Prepared discretize(const PgGlobalPatch& patch, const PgValues& q, const Conditions& a,
                              const Limits& limits, Work& work, Variations* delta = nullptr) {
    const std::uint64_t m = a.chordwise, n = a.spanwise;
    if (!m || !n || a.step <= 0 || a.key.patch != patch.physical)
        throw Failure(Code::InvalidInput, "j1.grid");
    if (m + 2 > limits.bytes / (n + 1) /
                    (sizeof(Point) + sizeof(Face) + sizeof(PgSample) + 4 * sizeof(Edge)))
        throw Failure(Code::ResourceExceeded, "j1.mesh");
    std::vector<Point> points;
    std::vector<Face> faces;
    std::vector<Edge> edges;
    std::vector<DirectedEdge> trailing;
    std::vector<PgSample> samples;
    std::vector<transfer::Site> sites;
    std::map<std::pair<PointId, PointId>, EdgeId> ids;
    auto edge = [&](PointId x, PointId y) {
        const auto pair = std::minmax(x, y);
        auto [it, added] = ids.emplace(pair, EdgeId{edges.size()});
        if (added)
            edges.push_back({it->second, pair.first, pair.second});
        return DirectedEdge{it->second, x < y ? 1 : -1};
    };
    auto id = [&](std::uint64_t i, std::uint64_t j) { return PointId{i * (n + 1) + j}; };
    auto site = [&](transfer::Kind k, std::uint64_t number, const Q& chord, const Q& span) {
        sites.push_back({k, number, {0, -1}, {1, 0}});
        samples.push_back(locate(patch.partition, span, 1 - chord, work));
    };
    for (std::uint64_t i = 0; i <= m + 1; ++i)
        for (std::uint64_t j = 0; j <= n; ++j) {
            work.tick();
            points.push_back({id(i, j), {patch.physical}, a.key.generation, {}, {}});
            if (i <= m)
                site(transfer::Kind::Vertex, id(i, j).value, i == m ? Q(1) : Q(4 * i + 1, 4 * m),
                     Q(j, n));
        }
    for (std::uint64_t i = 0; i <= m; ++i)
        for (std::uint64_t j = 0; j < n; ++j) {
            work.tick();
            const auto u = id(i, j), v = id(i, j + 1), w = id(i + 1, j + 1), z = id(i + 1, j);
            const FaceId face{i * n + j};
            Quad quad{{FacetId{2 * face.value}, FacetId{2 * face.value + 1}},
                      {u, v, w, z},
                      {edge(u, v), edge(v, w), edge(w, z), edge(z, u)},
                      edge(u, w)};
            faces.push_back({face, i == m ? Role{Wake{{j}}} : Role{Bound{}}, quad});
            if (i == m)
                trailing.push_back(quad.boundary[0]);
            else
                site(transfer::Kind::Collocation, face.value, Q(4 * i + 3, 4 * m),
                     Q(2 * j + 1, 2 * n));
        }
    const auto rows = take(pg_samples(patch.transform, patch.frame, samples, limits.reference,
                                      limits.bytes, work.stop));
    if (delta)
        propagate(*delta, rows, sites, n, limits.conversion, work);
    Q peak = 0;
    for (std::uint64_t j = 0; j <= n; ++j) {
        const auto p = id(m, j).value;
        auto& tail = points[id(m + 1, j).value];
        PgTriple x{};
        for (std::size_t i = 0; i < q.size(); ++i) {
            work.tick();
            const auto& r = rows.shapes[p * q.size() + i].value;
            if (rows.geometry[p].g != 1)
                throw Failure(Code::Unsupported, "j1.curved");
            for (unsigned k = 0; k < 3; ++k)
                x[k] += (r.a + r.b) * q[i][k];
        }
        for (unsigned k = 0; k < 3; ++k) {
            const auto& r = rows.geometry[p].position[k];
            const Q advance = a.step * a.transport[k];
            tail.current[k] = pack(x[k] + advance, peak, limits.conversion.metres);
            tail.reference[k] = pack(r.a + r.b + advance, peak, limits.conversion.metres);
        }
    }
    const PgValues zero(q.size());
    auto prepared = take(transfer::prepare({a.key, rows, sites}, {a.key, q, zero, {1}},
                                           {points, edges, faces, trailing}, limits.conversion,
                                           limits.contact, work.remaining, work.stop));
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
                                          transfer::Widths& conversion) {
    const auto& limits = budget.value;
    const auto& stop = work.stop;

    auto prepared = discretize(trial.patch, position, a, limits, work, &v);
    conversion = prepared.error;

    const aero::detail::WingInput input{
        prepared.contact, prepared.kinematics, prepared.stations, {}, a.wind,
        a.origin,         a.core_radius,       a.density};
    const aero::detail::WingDirection delta{
        prepared.contact, prepared.kinematics, v.points, v.stations, {}, {}, {}, {}, circulation};
    return take(aero::detail::linearize_wing(
        input, delta, {limits.wing, budget.induction, budget.residual_scale, budget.output_width},
        stop));
}
} // namespace
numeric::Result<Candidate> evaluate(const structure::shell::PlateTrial& trial,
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
    auto prepared = discretize(trial.patch, out.structure_action.position, a, limits, work);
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

numeric::Result<Linearization> linearize(const structure::shell::PlateTrial& trial,
                                         structure::PgChartInput position, Direction direction,
                                         const Conditions& a, const TangentLimits& budget,
                                         const std::stop_token& stop) noexcept try {
    const auto& limits = budget.value;
    Work work{limits.actions, stop};
    work.tick();
    Linearization out{};
    auto& base = out.value;
    base.key = a.key;
    base.structure_action = take(
        structure::shell::plate_action(trial, position, direction.free, {}, limits.plate, stop));
    Variations v{base.structure_action.direction, {}, {}, {}};
    auto response = wing_derivative(trial, base.structure_action.position, a, budget, work, v,
                                    direction.circulation, base.conversion);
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

numeric::Result<State> detail::projected_trial(const shell::PlateTrial& trial, PgChartInput free,
                                               const shell::PlateStiffness& full, PgTraceId id,
                                               const Conditions& a, const NewtonLimits& budget,
                                               const std::stop_token& stop) noexcept try {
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
    auto prepared = discretize(trial.patch, out.position, a, limits, work, &v);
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
    if (budget.criteria) {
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
numeric::Result<Balance> detail::aerodynamic_action(const structure::shell::PlateTrial& trial,
                                                    const structure::PgValues& position,
                                                    structure::PgChartInput increment,
                                                    const Conditions& a,
                                                    const TangentLimits& budget,
                                                    const std::stop_token& stop) noexcept try {
    Work work{budget.value.actions, stop};
    auto dq = take(trial.chart.tangent(increment, budget.value.plate.chart, stop));
    Variations v{dq, {}, {}, {}};
    transfer::Widths conversion{};
    auto response = wing_derivative(trial, position, a, budget, work, v,
                                    aero::detail::EliminateCirculation{}, conversion);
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
