#include "coupled/static_rank.hpp"

#include "aero/scatter_replay.hpp"
#include "coupled/measured_wing.hpp"
#include "coupled/pg_grid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace uvlas::coupled::j1 {
namespace {
using namespace numeric;
using namespace structure;
using Q = Rational;
namespace flow = aero::detail;
template <class T>
T take(Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
void require(bool ok, Code c = Code::StaleGeneration) {
    if (!ok)
        throw c;
}
Q exact(WordPair x) {
    require(std::isfinite(x.hi) && std::isfinite(x.lo), Code::Nonfinite);
    return Q(x.hi) + Q(x.lo);
}
PgTriple real(const aero::Position& x) {
    return {exact(x[0]), exact(x[1]), exact(x[2])};
}
struct Point {
    const shell::PlateTrial& trial;
    const FreeEquilibrium& eq;
    const TangentLimits& limits;
    const Conditions& a;
    const MappingLimits map;
    const std::stop_token& stop;
    const PlateGrid plan;
    const std::size_t p, v, wake, m, n;
    const Q& speed;
    const Q& projection;
    const ComparisonLimits& cap;
    const ExecutionBudget* clock;
    void poll() const {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (clock)
            (void)take(clock->inspect(stop));
    }
    std::vector<Q> transpose() const {
        grid::Work visits{map.actions, stop};
        const auto mesh = grid::build(trial.patch, plan, 0, map, visits);
        const auto nf = m / 3;
        require(mesh.points.size() == v && nf <= map.bytes / sizeof(Q) / v, Code::ResourceExceeded);
        std::vector<Q> result(nf * v);
        PgValues unit(nf);
        for (std::size_t k = 0; k < nf; ++k) {
            poll();
            unit[k] = {1, 1, 1};
            const auto column =
                take(trial.chart.tangent({eq.branch.chart, unit}, limits.value.plate.chart, stop));
            unit[k] = {};
            require(column.size() == mesh.rows.columns);
            for (std::size_t i = 0; i < v; ++i) {
                require(mesh.sites.at(i).kind == transfer::Kind::Vertex && mesh.sites[i].id == i &&
                            mesh.rows.geometry.at(i).g == 1,
                        Code::Unsupported);
                for (std::size_t j = 0; j < column.size(); ++j) {
                    visits.tick();
                    require(column[j][0] == column[j][1] && column[j][0] == column[j][2],
                            Code::Unsupported);
                    const auto& shape = mesh.rows.shapes.at(i * column.size() + j).value;
                    result[k * v + i] += (shape.a + shape.b) * column[j][0];
                }
            }
        }
        return result;
    }
    std::vector<ComparisonEntry> column(std::size_t j, const shell::PlateSystem& K,
                                        const std::vector<Q>& T, flow::StaticReplay terms,
                                        flow::FixedScatterTerms& wing_table) const {
        poll();
        const auto& base = eq.branch.solution;
        const auto& wing = base.wing;
        const auto& top = wing.geometry->topology();
        const auto points = top.input().points;
        const auto& q = base.position;
        const PgValues zero(q.size());
        PgValues unit(m / 3);
        if (j < m)
            unit[j / 3][j % 3] = 1;
        const auto dq =
            j < m
                ? take(trial.chart.tangent({eq.branch.chart, unit}, limits.value.plate.chart, stop))
                : zero;
        auto measured = take(mapping::measured_wing(trial.patch, plan, {a.key, q, zero, {1}},
                                                    {a.key, dq, zero, {1}}, map, stop));
        require(measured.points.size() == v && measured.motion.bound.size() == v &&
                measured.stations.size() == p);
        std::vector<flow::PointVariation> motion;
        for (std::size_t i = 0; i < v; ++i) {
            const auto& b = measured.motion.bound[i];
            require(b.point.value == i && points[i].id == b.point &&
                    real(points[i].current) == measured.points[i].value);
            motion.push_back({b.point, b.location, {}});
        }
        for (std::size_t i = 0; i < wake; ++i) {
            const auto& w = eq.wake[i];
            require(w.id.value == v + i && points[v + i].id == w.id &&
                    real(points[v + i].current) == real(w.current));
            aero::Position d{};
            const bool active = j >= m + p && j < n && (j - m - p) / 3 == i;
            if (active)
                d[(j - m - p) % 3] = {1, 0};
            motion.push_back({w.id, d, {}});
            measured.points.push_back({real(w.current), active ? 1 : 0, 0, 0});
        }
        std::vector<flow::Station> stations;
        std::vector<flow::CirculationVariation> circulation;
        Q gamma{};
        for (std::size_t i = 0; i < p; ++i) {
            const auto& s = wing.rows[i].station;
            const auto& f = measured.stations[i];
            require(s.face.value == i && real(s.location) == f.position.value &&
                    real(s.chord_tangent) == f.chord.value &&
                    real(s.span_tangent) == f.span.value &&
                    real(s.surface_velocity) == f.velocity.value);
            stations.push_back(s);
            circulation.push_back({s.face, {j == m + i ? 1. : 0., 0}});
            require(std::isfinite(wing.rows[i].circulation), Code::Nonfinite);
            gamma = std::max(gamma, Q(std::abs(wing.rows[i].circulation)));
        }
        Q wind_norm{}, wind_gap{};
        if (j == n)
            wind_gap = projection / speed;
        aero::Position wind{};
        if (j == n)
            for (unsigned k = 0; k < 3; ++k) {
                const Q d = exact(a.wind[k]) / speed;
                Q gap{};
                wind[k] = grid::pack(d, gap, map.conversion.speed);
                wind_norm += abs(d);
                wind_gap += abs(d - exact(wind[k]));
            }
        const flow::WingInput input{wing.geometry, wing.mapping, stations,      {},
                                    a.wind,        a.origin,     a.core_radius, a.density};
        const flow::WingDirection delta{wing.geometry,
                                        wing.mapping,
                                        motion,
                                        measured.motion.stations,
                                        wind,
                                        {},
                                        {},
                                        {},
                                        std::span<const flow::CirculationVariation>(circulation)};
        // Station terms arrive first, followed by load midpoints.
        // Charge the actual payload before offering any space to the wake.
        const flow::StaticReplay wing_replay{wing_table, terms.populate_bytes};
        const auto response = take(flow::linearize_wing(
            input, delta,
            {limits.value.wing, limits.induction, limits.residual_scale, limits.output_width}, stop,
            &wing_replay));
        if (terms.populate_bytes) {
            require(wing_table.bytes() <= *terms.populate_bytes, Code::ResourceExceeded);
            *terms.populate_bytes -= wing_table.bytes();
        }
        for (std::size_t i = 0; i < p; ++i)
            require(response.value.rows.at(i).circulation == wing.rows[i].circulation &&
                    exact(response.rows.at(i).circulation) == exact(circulation[i].delta));
        const auto age = take(detail::age_action(response.value, a, limits, motion, response.rows,
                                                 stop, wind, terms));
        std::vector<mapping::Facet> facets;
        for (const auto& f : top.facets())
            facets.push_back({std::holds_alternative<aero::Bound>(f.role),
                              {f.vertices[0].value, f.vertices[1].value, f.vertices[2].value}});
        std::vector<std::array<std::size_t, 2>> edges;
        for (const auto& e : response.value.edges)
            edges.push_back({e.first.value, e.last.value});
        const mapping::Input in{exact(a.core_radius),
                                Q(a.density),
                                real(a.wind),
                                gamma,
                                j >= m && j < m + p ? 1 : 0,
                                0,
                                measured.points,
                                measured.surface_velocity,
                                measured.stations,
                                facets,
                                edges,
                                false,
                                true,
                                wind_norm,
                                wind_gap,
                                projection};
        const auto width =
            take(mapping::propagate(in, {p, cap.input_bits, map.actions}, stop, clock));
        std::vector<ComparisonEntry> rows(n);
        for (std::size_t i = 0; i < m && j < m; ++i) {
            const auto b = std::max(i, j);
            rows[i] = {K.scale * K.tangent.at(b * (b + 1) / 2 + std::min(i, j)), K.tangent_error};
        }
        for (std::size_t i = 0; i < v; ++i) {
            const auto& vertex = response.vertices.at(i);
            require(vertex.point.value == i);
            for (unsigned k = 0; k < 3; ++k) {
                const auto [y, r] = grid::read(vertex.force[k]);
                for (std::size_t l = 0; l < m / 3; ++l) {
                    const auto& t = T[l * v + i];
                    auto& row = rows[3 * l + k];
                    row.center -= t * y;
                    row.radius += abs(t) * (r + width.vertex_force.at(i));
                }
            }
        }
        for (std::size_t i = 0; i < p; ++i) {
            const auto [y, r] = grid::read(response.rows[i].residual);
            rows[m + i] = {y, r + width.normal_speed.at(i)};
        }
        for (std::size_t i = 0; i < wake; ++i) {
            Q gap = width.material_speed.at(i);
            if (i <= p)
                gap = (gap + width.trailing_speed.at(i)) / 2 +
                      measured.points[p + 1 + i].direction_gap / a.step;
            else if (i < v)
                // Only age 2 still sees the trailing edge in its BDF2 stencil.
                // All three positions from age 3 on are material coordinates.
                gap += measured.points[i].direction_gap / (2 * a.step);
            for (unsigned k = 0; k < 3; ++k)
                rows[m + p + 3 * i + k] = {age.residual.at(i)[k],
                                           age.width.at(i)[k] + gap + wind_gap};
        }
        return rows;
    }
};
} // namespace
Result<StaticRank> static_rank(const shell::PlateTrial& trial, const FreeEquilibrium& eq,
                               const Q& speed, const NewtonLimits& cfg, ComparisonLimits cap,
                               const std::stop_token& stop, const ExecutionBudget* clock,
                               const Q& projected_wind_gap) noexcept try {
    const auto& b = eq.branch;
    const auto& a = b.conditions;
    const auto& wing = b.solution.wing;
    const auto& limits = cfg.tangent.value;
    require(speed > 0 && a.step > 0, Code::InvalidInput);
    require(supports_static_rank(a.chordwise, a.spanwise, a.intervals), Code::Unsupported);
    const auto order = static_rank_order(b.free.size(), a.spanwise, a.intervals);
    require(order && *order <= cap.order && *order <= limits.bytes / sizeof(ComparisonEntry),
            Code::ResourceExceeded);
    const std::size_t p = a.spanwise, v = 2 * (p + 1), wake = a.intervals * (p + 1);
    const auto m = 3 * b.free.size(), n = *order;
    const Point x{
        trial,
        eq,
        cfg.tangent,
        a,
        {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact},
        stop,
        {a.key, 1, a.spanwise},
        p,
        v,
        wake,
        m,
        n,
        speed,
        projected_wind_gap,
        cap,
        clock};
    x.poll();
    require(b.chart == trial.chart.data().id && b.solution.key == a.key &&
            b.material.young == trial.material.young &&
            b.material.poisson == trial.material.poisson && wing.geometry && wing.mapping &&
            wing.geometry->topology().input().points.size() == v + wake && wing.rows.size() == p &&
            eq.wake.size() == wake && real(wing.wind) == real(a.wind) &&
            exact(wing.radius) == exact(a.core_radius) && wing.density == a.density);
    const auto check_bits = [&](const Q& y) {
        require(boost::multiprecision::msb(denominator(y)) < cap.input_bits &&
                    (!y || boost::multiprecision::msb(abs(numerator(y))) < cap.input_bits),
                Code::ResourceExceeded);
    };
    check_bits(speed);
    check_bits(projected_wind_gap);
    require(projected_wind_gap >= 0, Code::InvalidInput);
    Q square{};
    for (const auto w : a.wind)
        square += exact(w) * exact(w);
    // Each wind component may have been converted within the map budget.
    const Q gap = 3 * limits.conversion.speed + projected_wind_gap;
    require(square > 0 && gap >= 0 && square <= (speed + gap) * (speed + gap) &&
                (speed <= gap || square >= (speed - gap) * (speed - gap)),
            Code::InvalidInput);
    const PgChartInput state{b.chart, b.free};
    require(take(trial.chart.position(state, limits.plate.chart, stop)) == b.solution.position);
    auto builder = take(ComparisonColumns::start(
        {a.key.model, a.key.trial, a.key.generation, n, 1, 1, 1, 1}, n, cap, stop, clock));
    const auto K = take(take(shell::PlateStiffness::prepare(trial, 256, limits.plate, stop))
                            .assemble(state, cfg.assembly, stop));
    require(K.order == m);
    const auto T = x.transpose();
    StaticRank result{};
    flow::FixedScatterTerms terms, wing_table;
    // All columns use the same static geometry and age stencil. Keep
    // only the spare payload after reserving the complete comparison.
    const auto plan = take(comparison_plan(n));
    require(cap.bytes >= plan.preparation_bytes, Code::ResourceExceeded);
    auto available = cap.bytes - plan.preparation_bytes;
    // Both tables can coexist. Respect any shared P1 result limit,
    // leaving one local result live while evaluating either block.
    if (const auto& limit = cfg.tangent.induction.local.budget) {
        const auto bytes = limit->capacity.result_bytes;
        available = std::min<std::uint64_t>(
            available, bytes > sizeof(flow::P1Result) ? bytes - sizeof(flow::P1Result) : 0);
    }
    flow::StaticReplay replay{terms, available};
    for (std::size_t j = 0; j <= n; ++j) {
        auto rows = x.column(j, K, T, replay, wing_table);
        replay.populate_bytes.reset();
        for (std::size_t i = 0; i < n; ++i) {
            if (j == n) {
                check_bits(rows[i].center);
                check_bits(rows[i].radius);
            }
            auto& peak = result.peak_width[i < m ? 0 : i < m + p ? 1 : 2];
            peak = std::max(peak, rows[i].radius);
        }
        if (j == n)
            result.speed = std::move(rows);
        else if (auto r = builder.append(j, rows, stop, clock); !r)
            throw r.error();
    }
    const auto comparison = take(std::move(builder).finish(stop, clock));
    result.rank = {BranchKind::Regular, {n, n}, {n, n}, comparison.contraction()};
    result.comparison_bytes = comparison.preparation_bytes();
    result.comparison_actions = comparison.preparation_actions();
    return result;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code c) {
    return std::unexpected(Failure(c, "j1.static.rank"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.static.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.static.length"));
} catch (const std::out_of_range&) {
    return std::unexpected(Failure(Code::InvalidInput, "j1.static.shape"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.static.arithmetic"));
}
} // namespace uvlas::coupled::j1
