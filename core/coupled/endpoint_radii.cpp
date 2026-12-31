#include "coupled/endpoint_radii.hpp"

#include "coupled/pg_grid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace uvlas::coupled::j1::mapping {
namespace {
using namespace numeric;
namespace flow = aero::detail;
using Q = Scalar;
template <class T>
T take(Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
void require(bool condition, Code code = Code::StaleGeneration) {
    if (!condition)
        throw code;
}
Q exact(WordPair x) {
    require(std::isfinite(x.hi) && std::isfinite(x.lo), Code::Nonfinite);
    return Q(x.hi) + Q(x.lo);
}
Vector real(const aero::Position& x) {
    return {exact(x[0]), exact(x[1]), exact(x[2])};
}
Q norm(const aero::Position& x) {
    const auto v = real(x);
    return abs(v[0]) + abs(v[1]) + abs(v[2]);
}
void include(Q& peak, WordPair x) {
    peak = std::max(peak, Q(abs(exact(x))));
}
struct Work {
    Limits cap;
    const std::stop_token& stop;
    const ExecutionBudget* clock;
    void charge(std::uint64_t count = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (clock)
            (void)take(clock->inspect(stop));
        require(count <= cap.actions, Code::ResourceExceeded);
        cap.actions -= count;
    }
};
struct Trace {
    Q gamma{}, derivative{}, rate{};
};
void check_station(std::size_t i, const flow::Station& s, const Station& f) {
    require(s.face.value == i && real(s.location) == f.position.value &&
            real(s.surface_velocity) == f.velocity.value &&
            real(s.chord_tangent) == f.chord.value && real(s.span_tangent) == f.span.value);
}
void check_stations(const MeasuredWing& m, const flow::UnsteadySolution& value, Work& work) {
    require(value.mapping && m.motion.value.kinematics && m.motion.value.contact);
    const auto a = value.mapping->motion(), b = m.motion.value.kinematics->motion();
    require(a.dofs.size() == b.dofs.size() && a.jacobian.size() == b.jacobian.size() &&
            std::ranges::equal(a.offsets, b.offsets));
    for (std::size_t i = 0; i < a.dofs.size(); ++i) {
        work.charge();
        const auto& u = a.dofs[i];
        const auto& v = b.dofs[i];
        require(u.id == v.id && u.unit == v.unit && u.basis == v.basis && u.version == v.version &&
                exact(u.velocity) == exact(v.velocity));
    }
    for (std::size_t i = 0; i < a.jacobian.size(); ++i) {
        work.charge();
        require(a.jacobian[i].column == b.jacobian[i].column &&
                exact(a.jacobian[i].coefficient) == exact(b.jacobian[i].coefficient));
    }
    for (std::size_t i = 0; i < value.rows.size(); ++i) {
        const auto& s = value.rows[i].equation.station;
        const auto& f = m.stations.at(i);
        check_station(i, s, f);
    }
}
Radii apply(const MeasuredWing& m, const flow::WakeGrowth& wake, double density,
            std::span<const std::array<std::size_t, 2>> edges,
            std::span<const aero::Position> material, Trace trace, bool parent, Work& work) {
    const auto p = wake.circulation().size(), n = 2 * (p + 1);
    const auto count = material.size();
    const auto& top = wake.geometry()->topology();
    const auto points = top.input().points;
    require(m.points.size() == n && m.surface_velocity.size() == n && m.stations.size() == p &&
            points.size() == n + count && top.facets().size() == 2 * p * (1 + count / (p + 1)) &&
            edges.size() == 2 * p + 1 && wake.rows().size() == count &&
            wake.front().size() == p + 1);
    auto nodes = m.points;
    nodes.reserve(n + count);
    for (std::size_t i = 0; i < n; ++i) {
        work.charge();
        require(points[i].id.value == i && real(points[i].current) == m.points[i].value);
    }
    for (std::size_t i = 0; i < count; ++i) {
        work.charge();
        const auto& r = wake.rows()[i];
        require(r.vertex.value == n + i && points[n + i].id == r.vertex &&
                real(r.position) == real(points[n + i].current));
        nodes.push_back({real(r.position), norm(material[i]), 0, 0});
    }
    std::vector<Facet> facets;
    facets.reserve(top.facets().size());
    for (const auto& f : top.facets()) {
        work.charge();
        facets.push_back({std::holds_alternative<aero::Bound>(f.role),
                          {f.vertices[0].value, f.vertices[1].value, f.vertices[2].value}});
    }
    for (const auto& s : wake.strengths()) {
        work.charge();
        require(exact(s.value.imag) == 0, Code::Unsupported);
        include(trace.gamma, s.value.real);
    }
    const Input in{exact(wake.model().radius),
                   Q(density),
                   real(wake.wind()),
                   trace.gamma,
                   trace.derivative,
                   trace.rate,
                   nodes,
                   m.surface_velocity,
                   m.stations,
                   facets,
                   edges,
                   parent};
    auto result = take(propagate(in, work.cap, work.stop, work.clock));
    work.charge(result.actions);
    return result;
}
MeasuredWing previous(const TransientModel& model, const StepVariation& d,
                      const TransientLimits& limits, const std::stop_token& stop) {
    const auto& t = model.plate.trial;
    const auto& state = d.owner->current();
    const auto& grid = d.owner->grid();
    require(d.current.id == state.id && d.current.time == state.time);
    const auto q = take(t.chart.position({state.id, state.position}, limits.plate.chart, stop));
    const auto dq = take(t.chart.tangent({state.id, d.current.position}, limits.plate.chart, stop));
    return take(measured_wing(t.patch, grid, {grid.key, q, state.velocity, {1}},
                              {grid.key, dq, d.current.velocity, {1}}, limits.mapping, stop));
}
} // namespace
Result<NormalRadii> normal_radii(const TransientModel& model, const TransientParent::Owner& parent,
                                 const MeasuredWing& m, const flow::NormalDirection& d, Limits cap,
                                 const std::stop_token& stop, const ExecutionBudget* clock) noexcept
    try {
    Work work{cap, stop, clock};
    work.charge();
    require(parent && parent->matches_model(model) && parent->wake() &&
            parent->grid().key == m.motion.value.key);
    const auto& wake = *parent->wake();
    const auto p = wake.circulation().size(), count = wake.rows().size();
    constexpr auto max = std::numeric_limits<std::size_t>::max();
    require(p <= cap.panels && p <= (max - 2) / 2, Code::ResourceExceeded);
    // At a stored frame the normal equation uses the actual geometry and
    // strengths. The transport law only enters the step residual, whose
    // separate endpoint check below still requires free convection.
    const auto transport = wake.model().transport;
    require(p && model.grid.chordwise == 1 && model.grid.spanwise == p &&
                (transport == flow::Transport::Free || transport == flow::Transport::Prescribed) &&
                count && count % (p + 1) == 0,
            Code::Unsupported);
    const auto n = 2 * (p + 1);
    require(count <= max - n && count / (p + 1) < max / (2 * p), Code::ResourceExceeded);
    const auto& wing = m.motion;
    require(wing.bound.size() == n && d.bound.size() == n && m.stations.size() == p &&
            wing.stations.size() == p && wing.value.stations.size() == p &&
            d.stations.size() == p && d.material.size() == count && d.circulation.size() == p &&
            wake.bands().size() >= p && d.released.size() == wake.bands().size() - p);
    std::vector<std::array<std::size_t, 2>> edges;
    edges.reserve(2 * p + 1);
    // Same one-chord grid as pg_motion: the leading spanwise edges
    // and all chordwise edges, excluding trailing edges and diagonals.
    for (std::size_t i = 0; i < n; ++i) {
        work.charge();
        const auto& b = d.bound[i];
        require(b.point.value == i && b.point == wing.bound[i].point &&
                real(b.direction) == real(wing.bound[i].location));
        if (i < p)
            edges.push_back({i, i + 1});
        if (i <= p)
            edges.push_back({i, i + p + 1});
    }
    Trace trace{};
    for (std::size_t i = 0; i < p; ++i) {
        work.charge();
        check_station(i, wing.value.stations[i], m.stations[i]);
        const auto& a = wing.stations[i];
        const auto& b = d.stations[i];
        require(a.face.value == i && b.face == a.face && real(a.location) == real(b.location) &&
                real(a.surface_velocity) == real(b.surface_velocity) &&
                real(a.chord_tangent) == real(b.chord_tangent) &&
                real(a.span_tangent) == real(b.span_tangent));
        require(d.circulation[i].face == a.face && wake.circulation()[i].face == a.face);
        include(trace.derivative, d.circulation[i].delta);
    }
    for (std::size_t i = 0; i < d.released.size(); ++i) {
        work.charge();
        const auto& b = wake.bands()[i];
        require(d.released[i].trailing == b.trailing && d.released[i].epoch == b.epoch &&
                b.epoch != wake.material_epoch());
        include(trace.derivative, d.released[i].mu);
    }
    std::vector<aero::Position> material;
    material.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        work.charge();
        require(d.material[i].id == wake.rows()[i].id);
        material.push_back(d.material[i].position);
    }
    auto projected = apply(m, wake, model.air_density, edges, material, trace, false, work);
    // A station increment may alias the measured motion. Compare its norm
    // with the independently accumulated pre-packing L1 norm and gap.
    const auto check_direction = [](const Field& f, const aero::Position& y) {
        require(abs(f.direction - norm(y)) <= f.direction_gap);
    };
    for (std::size_t i = 0; i < n; ++i) {
        work.charge();
        check_direction(m.points[i], d.bound[i].direction);
    }
    for (std::size_t i = 0; i < p; ++i) {
        work.charge();
        const auto& a = m.stations[i];
        const auto& b = d.stations[i];
        check_direction(a.position, b.location);
        check_direction(a.velocity, b.surface_velocity);
        check_direction(a.chord, b.chord_tangent);
        check_direction(a.span, b.span_tangent);
    }
    return NormalRadii{std::move(projected.normal_speed), cap.actions - work.cap.actions};
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code code) {
    return std::unexpected(Failure(code, "mapping.normal_rows"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "mapping.normal_rows.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "mapping.normal_rows.length"));
} catch (const std::out_of_range&) {
    return std::unexpected(Failure(Code::InvalidInput, "mapping.normal_rows.shape"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "mapping.normal_rows.arithmetic"));
}
Result<EndpointRadii>
endpoint_radii(const TransientModel& model, const TransientInput& x, const TransientLimits& limits,
               const MeasuredWing& m, const flow::UnsteadyTangent& air,
               std::span<const aero::Position> material, const StepVariation* history, Limits cap,
               const std::stop_token& stop, const ExecutionBudget* clock) noexcept try {
    Work work{cap, stop, clock};
    work.charge();
    const auto& value = air.value;
    require(x.parent && x.parent->matches_model(model) && value.parent && value.candidate &&
            value.parent == x.parent->wake() && x.key == m.motion.value.key);
    const auto& old = *value.parent;
    const auto& now = *value.candidate;
    const auto p = value.rows.size();
    constexpr auto max = std::numeric_limits<std::size_t>::max();
    require(p <= cap.panels && p <= (max - 2) / 2, Code::ResourceExceeded);
    const auto rows = old.material_epoch().value;
    require(p && model.grid.chordwise == 1 && model.grid.spanwise == p && now.shifted_window() &&
                rows > 0 && now.model().transport == flow::Transport::Free &&
                old.model().transport == flow::Transport::Free && old.epoch().value != 0,
            Code::Unsupported);
    require(rows <= (max - 2 * (p + 1)) / (p + 1) && rows <= max / (2 * p) - 1,
            Code::ResourceExceeded);
    const auto n = static_cast<std::size_t>(rows) * (p + 1);
    const Q h = exact(old.model().step);
    require(h > 0 && h == model.plate.step && h == exact(now.model().step) &&
            exact(old.model().radius) == exact(now.model().radius) &&
            x.time == x.parent->current().time + h && value.density == model.air_density &&
            real(x.wind) == real(value.wind) && real(x.wind) == real(old.wind()) &&
            real(x.wind) == real(now.wind()));
    require(air.rows.size() == p && now.circulation().size() == p &&
            old.circulation().size() == p && old.prior_circulation().size() == p &&
            now.rows().size() == n && old.rows().size() == n && air.transport.size() == n &&
            air.bands.size() == now.bands().size() && old.bands().size() >= p);
    require(material.size() == n && x.positions.size() == n, Code::InvalidInput);
    for (std::size_t i = 0; i < n; ++i) {
        work.charge();
        const auto& row = now.rows()[i];
        require(row.id == x.positions[i].id && real(row.position) == real(x.positions[i].position));
        require(old.rows()[i].id.point == row.id.point &&
                real(old.rows()[i].position) == real(row.position));
    }
    if (history) {
        require(history->owner == x.parent && history->material.size() == n &&
                history->circulation.size() == p && history->prior.size() == p &&
                history->released.size() == old.bands().size() - p && history->initial.empty() &&
                norm(history->wind) == 0);
    }
    check_stations(m, value, work);
    Trace current{}, prior{};
    for (std::size_t i = 0; i < p; ++i) {
        work.charge();
        const auto id = air.rows[i].equation.face;
        const auto g = now.circulation()[i], before = old.circulation()[i],
                   earlier = old.prior_circulation()[i];
        require(id.value == i && id == g.face && id == before.face && id == earlier.face &&
                exact(g.gamma) == exact(before.gamma) && exact(g.gamma) == exact(earlier.gamma));
        include(current.gamma, g.gamma);
        include(prior.gamma, before.gamma);
        const auto dg = air.rows[i].equation.circulation;
        include(current.derivative, dg);
        Q prev{}, first{};
        if (history) {
            require(history->circulation[i].face == id && history->prior[i].face == id);
            prev = exact(history->circulation[i].delta);
            first = exact(history->prior[i].delta);
            include(prior.derivative, history->circulation[i].delta);
        }
        const Q rate = (3 * exact(dg) - 4 * prev + first) / (2 * h);
        const auto [center, width] = grid::read(air.rows[i].rate);
        require(abs(rate - center) <= width);
        current.rate = std::max(current.rate, Q(abs(rate)));
    }
    for (std::size_t i = 0; i < air.bands.size(); ++i) {
        work.charge();
        const auto& b = air.bands[i];
        require(b.trailing == now.bands()[i].trailing && b.epoch == now.bands()[i].epoch);
        if (!history && b.epoch != now.material_epoch())
            require(exact(b.mu) == 0);
        include(current.derivative, b.mu);
    }
    std::vector<std::array<std::size_t, 2>> edges;
    require(value.edges.size() == 2 * p + 1);
    edges.reserve(value.edges.size());
    for (const auto& e : value.edges) {
        work.charge();
        edges.push_back({e.load.first.value, e.load.last.value});
    }
    auto projected = apply(m, now, value.density, edges, material, current, false, work);
    EndpointRadii out{std::move(projected.vertex_force), std::move(projected.normal_speed),
                      std::move(projected.material_speed), 0, std::move(projected.moment)};
    const auto origin = norm(value.origin);
    for (const auto& r : out.vertex_force)
        out.moment += origin * r;
    std::vector<Q> birth(p + 1);
    if (history) {
        for (std::size_t i = 0; i < history->released.size(); ++i) {
            work.charge();
            const auto& b = history->released[i];
            require(b.trailing == old.bands()[i].trailing && b.epoch == old.bands()[i].epoch);
            include(prior.derivative, b.mu);
        }
        std::vector<aero::Position> past;
        past.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            work.charge();
            require(history->material[i].id == old.rows()[i].id);
            past.push_back(history->material[i].position);
        }
        const auto parent = previous(model, *history, limits, stop);
        const auto before = apply(parent, old, value.density, edges, past, prior, true, work);
        for (std::size_t i = 0; i <= p; ++i) {
            // Birth includes the old TE direction itself, in addition
            // to the two induced velocity derivatives in the trapezoid.
            birth[i] =
                parent.points.at(p + 1 + i).direction_gap + h * before.trailing_speed.at(i) / 2;
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        work.charge();
        const auto& row = now.rows()[i];
        require(air.transport[i].id == row.id);
        if (i < n - (p + 1)) {
            require(row.stencil == flow::Stencil::Bdf2, Code::Unsupported);
        } else {
            require(row.stencil == flow::Stencil::Birth, Code::Unsupported);
            const auto point = row.id.point.value;
            require(point >= p + 1 && point < 2 * (p + 1));
            out.transport[i] = h * out.transport[i] / 2 + birth[point - p - 1];
        }
    }
    out.actions = cap.actions - work.cap.actions;
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code code) {
    return std::unexpected(Failure(code, "mapping.endpoint"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "mapping.endpoint.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "mapping.endpoint.length"));
} catch (const std::out_of_range&) {
    return std::unexpected(Failure(Code::InvalidInput, "mapping.endpoint.shape"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "mapping.endpoint.arithmetic"));
}
} // namespace uvlas::coupled::j1::mapping
