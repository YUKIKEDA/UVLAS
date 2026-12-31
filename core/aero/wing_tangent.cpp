#include "aero/wing_tangent.hpp"

#include "aero/p1_meter.hpp"
#include "aero/p1_motion.hpp"
#include "aero/scatter_replay.hpp"
#include "aero/steady_strips.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <map>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::aero::detail {
namespace {
using namespace p1vector;
using Count = std::uint64_t;
using Ord = std::size_t;
using Explicit = std::span<const CirculationVariation>;
V values(const std::array<ComplexEnclosure, 3>& v) {
    return {recover(v[0].real), recover(v[1].real), recover(v[2].real)};
}
struct Node {
    Ord index;
    V x, v, dx, dv, force;
};
struct Row {
    Position dx;
    V relative, delta, normal, dnormal;
};
struct Kappa {
    Interval gamma, delta;
};
struct Action {
    const WingInput& in;
    const WingDirection& delta;
    const WingTangentLimits& limits;
    WingTangent& out;
    std::stop_token stop;
    std::vector<FaceTrace> traces;
    std::vector<Strength> strengths;
    std::vector<Motion> motions;
    std::map<PointId, Node> points;
    std::map<FaceId, Ord> columns;
    std::vector<Row> rows;
    const V wind, dwind;
    const Count probe_steps;
    FixedScatterTerms::Cursor terms;
    Action(const WingInput& w, const WingDirection& d, const WingTangentLimits& l, WingTangent& t,
           std::stop_token token)
        : in(w),
          delta(d),
          limits(l),
          out(t),
          stop(token),
          wind(vector(w.wind)),
          dwind(vector(d.wind)),
          probe_steps(l.steady.capacity.query_steps) {}
    P1Enclosure save(const Interval& x) const {
        return p1::enclose(x, Interval(1), limits.induction.local.precision, limits.output_width);
    }
    EnclosedVector save(const V& v) const {
        return {save(v[0]), save(v[1]), save(v[2])};
    }
    void prepare() {
        const auto& top = in.geometry->topology();
        const auto raw = top.input();
        require(delta.points.size() <= raw.points.size() &&
                delta.stations.size() == out.value.rows.size());
        std::map<PointId, PointVariation> by_point;
        for (const auto& p : delta.points) {
            p1::check(stop);
            require(by_point.emplace(p.point, p).second);
        }
        for (Ord i = 0; i < raw.points.size(); ++i) {
            p1::check(stop);
            const auto& p = raw.points[i];
            if (p.alias_of)
                continue;
            const auto& d = by_point.at(p.id);
            motions.push_back({p.id, d.location});
            points.emplace(p.id, Node{i,
                                      vector(p.current),
                                      current_speed(*in.mapping, i),
                                      vector(d.location),
                                      vector(d.velocity),
                                      {}});
        }
        require(points.size() == delta.points.size());
        std::map<FaceId, Station> by_face;
        for (const auto& s : delta.stations)
            require(by_face.emplace(s.face, s).second);
        std::map<FaceId, WordPair> explicit_values;
        const auto* given = std::get_if<Explicit>(&delta.circulation);
        if (given) {
            require(given->size() == delta.stations.size());
            for (auto x : *given)
                require(explicit_values.emplace(x.face, x.delta).second);
        }
        for (const auto& base : out.value.rows) {
            p1::check(stop);
            const auto& s = base.station;
            const auto& d = by_face.at(s.face);
            const auto a = vector(s.chord_tangent), b = vector(s.span_tangent);
            const auto area = cross(a, b);
            const auto inverse = Interval(1) / square_root(dot(area, area), stop);
            const auto n = area * inverse;
            const auto da = cross(vector(d.chord_tangent), b) + cross(a, vector(d.span_tangent));
            const auto dn = (da - n * dot(n, da)) * inverse;
            columns.emplace(s.face, rows.size());
            rows.push_back({d.location, wind - vector(s.surface_velocity),
                            dwind - vector(d.surface_velocity), n, dn});
            const auto dg = given ? explicit_values.at(s.face) : WordPair{};
            strengths.push_back({{s.face.value}, {{base.circulation, 0}, {}}, {dg, {}}});
            traces.push_back({s.face, BoundColumn{{{s.face.value}, 1}}});
        }
        steady_strips(top, stop, [&](FaceId face, const TrailingEdge& t) {
            traces.push_back({face, ConstantWakeColumn{{{t.bound_face.value}, t.transfer}}});
        });
    }
    ScatterResult action(Source q, std::optional<Position> direction, std::optional<EdgeId> edge,
                         std::optional<MappedStation> station, Ord axis = 0) {
        ScatterInput input{in.geometry, {0},          q,  in.radius, traces, strengths, motions,
                           direction,   delta.radius, {}, edge,      station};
        input.dual[axis].real = {1, 0};
        auto eval = terms.scatter(input, limits.induction, stop);
        if (!eval)
            throw eval.error();
        p1::combine(out.induction, eval->usage);
        return std::move(*eval);
    }
    ScatterResult row_action(Ord i, Ord axis) {
        const auto& s = out.value.rows[i].station;
        return action(FreePoint{s.location}, rows[i].dx, std::nullopt,
                      MappedStation{s.face, probe_steps}, axis);
    }
    Interval residual(const Row& r, const ScatterResult& action_result) const {
        const V relative = r.relative + values(action_result.velocity);
        const auto primal = dot(r.normal, relative);
        const auto threshold = scalar(limits.steady.velocity_scale) * scalar(1e-11);
        require(!(threshold.low < absolute(primal).high), Code::LinearUnconverged);
        return dot(r.dnormal, relative) + dot(r.normal, r.delta + values(action_result.jvp));
    }
    void implicit() {
        // Keep Gamma fixed in the first JVP. Three Cartesian transposes
        // preserve the normal enclosure in the implicit coefficient row.
        const auto n = static_cast<Eigen::Index>(rows.size());
        Eigen::MatrixXd matrix(n, n);
        Eigen::VectorXd rhs(n);
        std::vector<Interval> row(rows.size());
        for (Ord i = 0; i < rows.size(); ++i) {
            const auto r = static_cast<Eigen::Index>(i);
            std::ranges::fill(row, Interval{});
            for (Ord k = 0; k < 3; ++k) {
                const auto u = row_action(i, k);
                if (k == 0) {
                    const auto b = save(-residual(rows[i], u));
                    rhs[r] = std::ldexp(b.center.hi + b.center.lo, b.exponent);
                }
                require(u.strengths.size() == rows.size());
                for (Ord j = 0; j < rows.size(); ++j) {
                    require(u.strengths[j].id == strengths[j].id);
                    row[j] = row[j] + rows[i].normal[k] * recover(u.strengths[j].gradient.real);
                }
            }
            for (Ord j = 0; j < rows.size(); ++j)
                matrix(r, static_cast<Eigen::Index>(j)) =
                    project(save(row[j]), limits.steady.matrix_absolute);
        }
        require(rhs.allFinite(), Code::PrecisionUnresolved);
        p1::check(stop);
        const Eigen::FullPivLU<Eigen::MatrixXd> lu(matrix);
        require(lu.isInvertible(), Code::FactorizationFailed);
        const Eigen::VectorXd dg = lu.solve(rhs);
        require(dg.allFinite(), Code::LinearUnconverged);
        for (Ord i = 0; i < rows.size(); ++i)
            strengths[i].direction.real = {dg[static_cast<Eigen::Index>(i)], 0};
    }
    void equations() {
        const bool eliminate = std::holds_alternative<EliminateCirculation>(delta.circulation);
        if (eliminate)
            implicit();
        const auto bound = scalar(limits.residual_scale) * scalar(1e-11);
        for (Ord i = 0; i < rows.size(); ++i) {
            p1::check(stop);
            const auto derivative = residual(rows[i], row_action(i, 0));
            if (eliminate)
                require(!(bound.low < absolute(derivative).high), Code::LinearUnconverged);
            out.rows.push_back({out.value.rows[i].station.face, strengths[i].direction.real,
                                save(derivative), save(rows[i].dnormal)});
        }
    }
    void loads() {
        std::map<EdgeId, Kappa> edges;
        for (const auto& facet : in.geometry->topology().facets()) {
            p1::check(stop);
            if (!std::holds_alternative<Bound>(facet.role))
                continue;
            const auto& c = strengths[columns.at(facet.face)];
            for (auto e : facet.induction) {
                auto& k = edges[e.id];
                k.gamma = k.gamma + scalar(c.value.real) * Interval(e.sign);
                k.delta = k.delta + scalar(c.direction.real) * Interval(e.sign);
            }
        }
        V total{}, moment{};
        Interval power;
        const auto half = scalar(.5);
        const auto density = scalar(in.density), ddensity = scalar(delta.density);
        const auto origin = vector(in.origin), dorigin = vector(delta.origin);
        for (const auto& e : out.value.edges) {
            p1::check(stop);
            auto& a = points.at(e.first);
            auto& b = points.at(e.last);
            const auto& k = edges.at(e.edge);
            const auto x = (a.x + b.x) * half, v = (a.v + b.v) * half;
            const auto dx = (a.dx + b.dx) * half, dv = (a.dv + b.dv) * half;
            const auto induced =
                action(SourceEdge{e.edge, {.5, 0}}, std::nullopt, e.edge, std::nullopt);
            const auto du = values(induced.jvp);
            const auto relative = wind + values(induced.velocity) - v;
            const auto drelative = dwind + du - dv;
            const auto pressure = cross(relative, b.x - a.x);
            const auto dp = cross(drelative, b.x - a.x) + cross(relative, b.dx - a.dx);
            const auto force = pressure * (density * k.gamma);
            const auto df =
                pressure * (ddensity * k.gamma + density * k.delta) + dp * (density * k.gamma);
            total = total + df;
            moment = moment + cross(dx - dorigin, force) + cross(x - origin, df);
            power = power + dot(dv, force) + dot(v, df);
            a.force = a.force + df * half;
            b.force = b.force + df * half;
            out.edges.push_back({e.edge, save(dx), save(dv), save(du), save(df)});
        }
        out.force = save(total);
        out.moment = save(moment);
        out.power = save(power);
        const auto map = in.mapping->motion();
        std::vector<Interval> generalized(map.dofs.size());
        for (const auto& node : out.value.vertices) {
            p1::check(stop);
            const auto& p = points.at(node.point);
            out.vertices.push_back({node.point, save(p.force)});
            for (Ord k = 0; k < 3; ++k) {
                const auto r = 3 * p.index + k;
                for (auto i = map.offsets[r]; i < map.offsets[r + 1]; ++i) {
                    p1::check(stop);
                    const auto& term = map.jacobian[static_cast<Ord>(i)];
                    const auto it = std::ranges::lower_bound(map.dofs, term.column, {}, &Dof::id);
                    auto& g = generalized[static_cast<Ord>(it - map.dofs.begin())];
                    g = g + scalar(term.coefficient) * p.force[k];
                }
            }
        }
        for (Ord i = 0; i < generalized.size(); ++i)
            out.generalized.push_back({map.dofs[i].id, save(generalized[i])});
    }
};
} // namespace

numeric::Result<P1Cost> plan_wing_induction(const WingInput& input,
                                            const WingDirection& d) noexcept {
    try {
        auto plan = plan_wing(input);
        if (!plan)
            return std::unexpected(plan.error());
        require(d.geometry == input.geometry && d.mapping == input.mapping, Code::StaleGeneration);
        require(input.stations.size() == d.stations.size());
        auto queries = plan->queries;
        if (std::holds_alternative<EliminateCirculation>(d.circulation))
            queries = p1::checked_add(queries, p1::checked_product(2, d.stations.size()));
        else
            queries -= d.stations.size();
        return plan_p1(input.geometry->topology().facets().size(), 0, queries);
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "wing tangent plan"));
    }
}
numeric::Result<WingTangent> linearize_wing(const WingInput& input, const WingDirection& d,
                                            WingTangentLimits limits, std::stop_token stop,
                                            const StaticReplay* replay) noexcept {
    try {
        p1::check(stop);
        require(std::isfinite(limits.output_width) && limits.output_width >= 0 &&
                std::isfinite(limits.residual_scale) && limits.residual_scale > 0);
        auto plan = plan_wing_induction(input, d);
        if (!plan)
            return std::unexpected(plan.error());
        p1::admit(*plan, limits.induction.local.budget);
        auto value = solve_wing(input, limits.steady, stop);
        if (!value)
            return std::unexpected(value.error());
        WingTangent result{};
        result.value = std::move(*value);
        result.induction.reservation = *plan;
        Action action(input, d, limits, result, stop);
        if (replay && std::holds_alternative<Explicit>(d.circulation)) {
            if (replay->populate_bytes) {
                // Explicit columns visit each station and each physical
                // load edge once. Do not reserve unused forecast queries.
                const auto calls = p1::checked_product(
                    input.geometry->topology().facets().size(),
                    p1::checked_add(result.value.rows.size(), result.value.edges.size()));
                const auto unit = FixedScatterTerms::entry_bytes();
                const auto need = std::min<Count>(calls, *replay->populate_bytes / unit) * unit;
                replay->terms.prepare_static(*plan, need);
                action.terms = FixedScatterTerms::Cursor(replay->terms);
            } else
                action.terms = FixedScatterTerms::Cursor(std::as_const(replay->terms));
        }
        action.prepare();
        action.equations();
        action.loads();
        p1::check(stop);
        return result;
    } catch (const numeric::Failure& f) {
        return std::unexpected(f);
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "wing tangent"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "wing tangent"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "wing tangent"));
    } catch (const std::out_of_range&) {
        return std::unexpected(numeric::Failure(Code::InvalidInput, "wing tangent owner"));
    } catch (...) {
        return std::unexpected(
            numeric::Failure(Code::PrecisionUnresolved, "wing tangent arithmetic"));
    }
}
} // namespace uvlas::aero::detail
