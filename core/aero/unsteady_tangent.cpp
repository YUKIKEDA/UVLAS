#include "aero/unsteady_tangent.hpp"

#include "aero/p1_meter.hpp"
#include "aero/p1_motion.hpp"
#include "aero/scatter_replay.hpp"
#include "aero/unsteady_factor.hpp"

#include <algorithm>
#include <bit>
#include <map>
#include <new>
#include <stdexcept>
#include <tuple>

namespace uvlas::aero::detail {
namespace {
using namespace p1vector;
using Ord = std::size_t;
using Band = std::pair<EdgeId, ReleaseEpoch>;
using Coefficients = std::map<FaceId, WordPair>;
using Directions = std::map<PointId, Position>;
using Explicit = std::span<const CirculationVariation>;
V unpack(const std::array<ComplexEnclosure, 3>& v) {
    return {recover(v[0].real), recover(v[1].real), recover(v[2].real)};
}
V unpack(const EnclosedVector& v) {
    return {recover(v[0]), recover(v[1]), recover(v[2])};
}
WordPair signed_value(WordPair x, int sign) {
    return sign > 0 ? x : WordPair{-x.hi, -x.lo};
}
struct Block {
    const WakeGrowth& wake;
    std::vector<Motion> motions;
    std::vector<Strength> columns;
    Directions dx;
    std::map<FaceId, Ord> indices;
    explicit Block(const WakeGrowth& w)
        : wake(w), columns(w.strengths().begin(), w.strengths().end()) {}
    WordPair& circulation(FaceId id) {
        return columns[indices.at(id)].direction.real;
    }
    void build(const Coefficients& gamma, const std::map<Band, WordPair>& mu,
               std::stop_token stop) {
        for (const auto& p : wake.geometry()->topology().input().points) {
            p1::check(stop);
            if (!p.alias_of)
                motions.push_back({p.id, dx.at(p.id)});
        }
        require(dx.size() == motions.size());
        std::map<StrengthId, Ord> offsets;
        for (Ord i = 0; i < columns.size(); ++i)
            offsets.emplace(columns[i].id, i);
        for (const auto& trace : wake.traces())
            if (auto b = std::get_if<BoundColumn>(&trace.columns)) {
                indices.emplace(trace.face, offsets.at(b->column.id));
                circulation(trace.face) = gamma.at(trace.face);
            }
        require(gamma.size() == indices.size());
        for (const auto& band : wake.bands()) {
            if (band.epoch == wake.material_epoch())
                continue;
            auto& column = columns[offsets.at(band.column.id)];
            column.direction.real =
                signed_value(mu.at({band.trailing, band.epoch}), band.column.sign);
        }
    }
};
struct Node {
    Ord row;
    V x, v, dx, dv, explicit_rate, force, df;
};
struct Row {
    Position dx;
    V n, dn, relative, drelative;
    Interval rate;
};
Row station_row(const Station& s, const Station& ds, const V& wind, const V& dwind,
                std::stop_token stop) {
    const auto a = vector(s.chord_tangent), b = vector(s.span_tangent);
    const auto area = cross(a, b),
               da = cross(vector(ds.chord_tangent), b) + cross(a, vector(ds.span_tangent));
    const auto norm2 = dot(area, area);
    require(norm2.low.m > 0, Code::GeometryInvalid);
    const auto inverse = Interval(1) / p1::square_root(norm2, stop);
    const auto n = area * inverse;
    return {ds.location,
            n,
            (da - n * dot(n, da)) * inverse,
            wind - vector(s.surface_velocity),
            dwind - vector(ds.surface_velocity),
            {}};
}
struct Induction {
    const UnsteadyLimits& limits;
    std::stop_token stop;
    P1Usage& usage;
    WordPair radius;
    FixedScatterTerms::Cursor terms;
    P1Enclosure save(const Interval& x) const {
        return p1::enclose(x, Interval(1), P1Precision::TwoWord, limits.output_width);
    }
    EnclosedVector save(const V& v) const {
        return {save(v[0]), save(v[1]), save(v[2])};
    }
    ScatterResult action(const Block& block, Source source, std::optional<Position> dx = {},
                         std::optional<EdgeId> edge = {},
                         std::optional<MappedStation> station = {}) {
        const auto& w = block.wake;
        ScatterInput query{w.geometry(),  {0},           source, w.model().radius, w.traces(),
                           block.columns, block.motions, dx,     radius,           {},
                           edge,          station};
        auto result = terms.scatter(query, limits.growth.scatter, stop);
        if (!result)
            throw result.error();
        p1::combine(usage, result->usage);
        return std::move(*result);
    }
    Interval residual(const Block& now, const Station& s, const Row& r) {
        const auto field =
            action(now, FreePoint{s.location}, r.dx, {}, MappedStation{s.face, limits.probe_steps});
        return dot(r.dn, r.relative + unpack(field.velocity)) +
               dot(r.n, r.drelative + unpack(field.jvp));
    }
};
struct Action : Induction {
    const UnsteadyInput& in;
    const UnsteadyDirection& d;
    UnsteadyTangent& out;
    const UnsteadySolution& linearization;
    Block parent, now;
    const V wind, dwind, origin, dorigin;
    const Interval h, rho, drho;
    Coefficients old, prior;
    std::map<FaceId, Interval> delta_old;
    std::map<Band, WordPair> mu;
    std::map<Material, PastMotion> past;
    std::map<DofId, Interval> dofs;
    std::map<std::tuple<PointId, Ord, DofId>, Interval> dj;
    std::map<PointId, Node> nodes;
    std::map<FaceId, Row> rows;
    V total{}, moment{};
    Interval power;
    V parent_wind{};
    Action(const UnsteadyInput& input, const UnsteadyDirection& direction, const UnsteadyLimits& l,
           std::stop_token token, UnsteadyTangent& result, const UnsteadySolution& state,
           P1Usage& work)
        : Induction{l, token, work, direction.radius, {}},
          in(input),
          d(direction),
          out(result),
          linearization(state),
          parent(*in.parent),
          now(*linearization.candidate),
          wind(vector(in.wind)),
          dwind(vector(d.wind)),
          origin(vector(in.origin)),
          dorigin(vector(d.origin)),
          h(scalar(parent.wake.model().step)),
          rho(scalar(in.density)),
          drho(scalar(d.density)) {}
    void history() {
        const auto* hist = std::get_if<HistoryVariation>(&d.history);
        const auto& w = parent.wake;
        if (hist) {
            parent_wind = vector(hist->wind);
            for (auto x : hist->bound)
                require(parent.dx.emplace(x.point, x.direction).second);
            for (auto x : hist->material)
                require(past.emplace(x.id, x).second);
            for (auto x : hist->released)
                require(mu.emplace(Band{x.trailing, x.epoch}, x.mu).second);
            for (auto x : hist->circulation)
                require(old.emplace(x.face, x.delta).second);
            for (auto x : hist->prior)
                require(prior.emplace(x.face, x.delta).second);
        } else {
            for (const auto& p : in.bound->topology().input().points)
                if (!p.alias_of)
                    parent.dx.emplace(p.id, Position{});
            for (const auto& r : w.rows())
                past.emplace(r.id, PastMotion{r.id, {}, {}});
            for (const auto& b : w.bands())
                if (b.epoch != w.material_epoch())
                    mu.emplace(Band{b.trailing, b.epoch}, WordPair{});
            for (auto x : w.circulation())
                old.emplace(x.face, WordPair{});
            for (auto x : w.prior_circulation())
                prior.emplace(x.face, WordPair{});
        }
        require(past.size() == w.rows().size() && prior.size() == w.prior_circulation().size() &&
                mu.size() == w.bands().size() - w.geometry()->topology().trailing().size());
        for (const auto& r : w.rows())
            require(parent.dx.emplace(r.vertex, past.at(r.id).position).second);
        parent.build(old, mu, stop);
        // The old attached trace is released once; its derivative is
        // the signed parent column, never the current endpoint unknown.
        for (const auto& t : w.geometry()->topology().trailing())
            require(mu.emplace(Band{t.wake_source.id, w.material_epoch()},
                               signed_value(old.at(t.bound_face), t.transfer))
                        .second);
        require(mu.size() == w.bands().size());
        if (w.epoch().value == 0) {
            require(d.initial.size() == old.size());
            for (auto r : d.initial)
                require(delta_old.emplace(r.face, h * scalar(r.rate)).second);
        } else {
            require(d.initial.empty());
            for (auto [f, g] : old)
                delta_old.emplace(f, scalar(g) - scalar(prior.at(f)));
        }
    }
    void geometry() {
        const auto map = in.mapping->motion();
        const auto points = in.bound->topology().input().points;
        std::map<PointId, BoundMotion> dx;
        for (const auto& x : d.bound)
            require(dx.emplace(x.point, x).second);
        for (auto x : d.dofs)
            require(dofs.emplace(x.id, scalar(x.velocity)).second);
        require(dofs.size() == map.dofs.size());
        std::map<DofId, Interval> speed;
        for (auto x : map.dofs) {
            require(dofs.contains(x.id));
            speed.emplace(x.id, scalar(x.velocity));
        }
        for (Ord i = 0; i < points.size(); ++i) {
            p1::check(stop);
            const auto& p = points[i];
            if (p.alias_of)
                continue;
            const auto& x = dx.at(p.id);
            const auto dv = vector(x.explicit_rate);
            Node node{
                i, vector(p.current), current_speed(*in.mapping, i), vector(x.location), dv, dv, {},
                {}};
            for (Ord k = 0; k < 3; ++k) {
                const Ord row = 3 * i + k;
                for (auto j = map.offsets[row]; j < map.offsets[row + 1]; ++j) {
                    const auto& a = map.jacobian[static_cast<Ord>(j)];
                    node.dv[k] = node.dv[k] + scalar(a.coefficient) * dofs.at(a.column);
                }
            }
            nodes.emplace(p.id, node);
            now.dx.emplace(p.id, x.location);
        }
        require(nodes.size() == dx.size());
        for (auto x : d.jacobian) {
            auto& node = nodes.at(x.point);
            const auto value = scalar(x.coefficient);
            require(x.axis < 3 && dj.emplace(std::tuple{x.point, x.axis, x.dof}, value).second);
            node.dv[x.axis] = node.dv[x.axis] + value * speed.at(x.dof);
        }
        std::map<Material, Position> location;
        for (auto x : d.positions)
            require(location.emplace(x.id, x.position).second);
        require(location.size() == now.wake.rows().size());
        for (const auto& r : now.wake.rows())
            now.dx.emplace(r.vertex, location.at(r.id));
        Coefficients gamma;
        if (auto given = std::get_if<Explicit>(&d.circulation)) {
            for (auto x : *given)
                require(gamma.emplace(x.face, x.delta).second);
        } else {
            for (const auto& x : linearization.rows)
                gamma.emplace(x.equation.station.face, WordPair{});
        }
        now.build(gamma, mu, stop);
        std::map<FaceId, Station> stations;
        for (const auto& x : d.stations)
            require(stations.emplace(x.face, x).second);
        require(stations.size() == gamma.size());
        for (const auto& s : in.stations) {
            const auto& ds = stations.at(s.face);
            rows.emplace(s.face, station_row(s, ds, wind, dwind, stop));
        }
    }
    Interval residual(const Station& s) {
        return Induction::residual(now, s, rows.at(s.face));
    }
    void equations(const endpoint::Factor& lu, bool eliminate, double scale) {
        const auto& base = linearization.rows;
        if (eliminate) {
            const auto original = terms;
            terms = terms.read_only();
            Eigen::VectorXd rhs(static_cast<Eigen::Index>(base.size()));
            for (Ord i = 0; i < base.size(); ++i)
                rhs[static_cast<Eigen::Index>(i)] =
                    project(save(-residual(base[i].equation.station)), limits.matrix_absolute);
            p1::check(stop);
            terms = original;
            const Eigen::VectorXd solved = lu.solve(rhs);
            require(solved.allFinite(), Code::LinearUnconverged);
            for (Ord i = 0; i < base.size(); ++i)
                now.circulation(base[i].equation.station.face) = {
                    solved[static_cast<Eigen::Index>(i)], 0};
        }
        const auto bound = scalar(1e-11) * scalar(scale);
        for (const auto& r : base) {
            const auto id = r.equation.station.face;
            const auto dg = now.circulation(id);
            const auto value = residual(r.equation.station);
            if (eliminate)
                require(!(bound.low < absolute(value).high), Code::LinearUnconverged);
            auto& row = rows.at(id);
            row.rate = (Interval(3) * (scalar(dg) - scalar(old.at(id))) - delta_old.at(id)) /
                       (Interval(2) * h);
            out.rows.push_back({{id, dg, save(value), save(row.dn)}, save(row.rate)});
        }
        for (const auto& t : now.wake.geometry()->topology().trailing())
            mu.emplace(Band{t.wake_source.id, now.wake.material_epoch()},
                       signed_value(now.circulation(t.bound_face), t.transfer));
        for (const auto& b : now.wake.bands())
            out.bands.push_back({b.trailing, b.epoch, mu.at({b.trailing, b.epoch})});
    }
    V velocity(const Block& block, PointId id, const V& flow) {
        if (block.wake.prescribed_sheet())
            return {};
        if (block.wake.model().transport == Transport::Prescribed)
            return flow;
        return flow + unpack(action(block, SourceVertex{id}).jvp);
    }
    void transport(bool positions_only = false) {
        if (!positions_only)
            for (const auto& a : now.wake.front()) {
                p1::check(stop);
                out.front.push_back({a.id, save(velocity(now, a.id.point, dwind))});
            }
        for (const auto& r : now.wake.rows()) {
            p1::check(stop);
            const auto v = velocity(now, r.vertex, dwind);
            const auto x = vector(now.dx.at(r.vertex));
            V result;
            if (r.stencil == Stencil::Trapezoid) {
                // The inherited material is already detached. Evaluate the
                // parent field at its old vertex, not at the parent TE.
                const auto offset = now.wake.shifted_window() ? parent.wake.front().size() : 0;
                const auto j = offset + out.transport.size();
                const auto prior_rows = parent.wake.rows();
                require(j < prior_rows.size() && prior_rows[j].id == r.id, Code::StaleGeneration);
                const auto old_v =
                    positions_only ? V{} : velocity(parent, prior_rows[j].vertex, parent_wind);
                result = x - vector(past.at(r.id).position) - (old_v + v) * (h / Interval(2));
            } else if (r.stencil == Stencil::Birth) {
                const auto old_v = positions_only ? V{} : velocity(parent, r.id.point, parent_wind);
                result = x - vector(parent.dx.at(r.id.point)) - (old_v + v) * (h / Interval(2));
            } else {
                const auto& p = past.at(r.id);
                const auto y = vector(p.position);
                result = ((x - y) * Interval(3) - (y - vector(p.previous))) *
                             (Interval(1) / (Interval(2) * h)) -
                         v;
            }
            out.transport.push_back({r.id, save(v), save(result)});
        }
    }
    void add(const V& x, const V& dx, const V& v, const V& dv, const V& f, const V& df) {
        total = total + df;
        moment = moment + cross(dx - dorigin, f) + cross(x - origin, df);
        power = power + dot(dv, f) + dot(v, df);
    }
    void loads() {
        const auto half = scalar(.5), third = Interval(1) / Interval(3);
        std::map<EdgeId, std::pair<Interval, Interval>> strengths;
        std::map<FaceId, Interval> gamma;
        std::map<FaceId, Ord> index;
        for (Ord j = 0; j < linearization.rows.size(); ++j)
            index.emplace(linearization.rows[j].equation.station.face, j);
        for (const auto& r : linearization.rows)
            gamma.emplace(r.equation.station.face, scalar(r.equation.circulation));
        Ord i = 0;
        for (const auto& face : in.bound->topology().facets()) {
            p1::check(stop);
            const auto& primal = linearization.triangles.at(i++);
            require(primal.facet == face.id);
            for (auto e : face.induction) {
                auto& [k, dk] = strengths[e.id];
                k = k + Interval(e.sign) * gamma.at(face.face);
                dk = dk + Interval(e.sign) * scalar(now.circulation(face.face));
            }
            auto& a = nodes.at(face.vertices[0]);
            auto& b = nodes.at(face.vertices[1]);
            auto& c = nodes.at(face.vertices[2]);
            const auto area = cross(b.x - a.x, c.x - a.x) * half;
            const auto da = (cross(b.dx - a.dx, c.x - a.x) + cross(b.x - a.x, c.dx - a.dx)) * half;
            const auto x = (a.x + b.x + c.x) * third, v = (a.v + b.v + c.v) * third;
            const auto dx = (a.dx + b.dx + c.dx) * third, dv = (a.dv + b.dv + c.dv) * third;
            const auto f = unpack(primal.force);
            const auto rate = recover(linearization.rows.at(index.at(face.face)).rate);
            const auto df =
                area * (drho * rate + rho * rows.at(face.face).rate) + da * (rho * rate);
            add(x, dx, v, dv, f, df);
            for (auto id : face.vertices) {
                auto& node = nodes.at(id);
                node.force = node.force + f * third;
                node.df = node.df + df * third;
            }
            out.triangles.push_back({face.face, face.id, save(dx), save(da), save(df)});
        }
        for (const auto& edge : linearization.edges) {
            const auto& e = edge.load;
            auto& a = nodes.at(e.first);
            auto& b = nodes.at(e.last);
            const auto x = (a.x + b.x) * half, v = (a.v + b.v) * half;
            const auto dx = (a.dx + b.dx) * half, dv = (a.dv + b.dv) * half;
            const auto [k, dk] = strengths.at(e.edge);
            const auto du = unpack(action(now, SourceEdge{e.edge, {.5, 0}}, {}, e.edge).jvp);
            const auto relative = wind + unpack(e.induced) - v;
            const auto dp = cross(dwind + du - dv, b.x - a.x) + cross(relative, b.dx - a.dx);
            const auto f = unpack(e.force);
            const auto df = cross(relative, b.x - a.x) * (drho * k + rho * dk) + dp * (rho * k);
            add(x, dx, v, dv, f, df);
            for (auto id : {e.first, e.last}) {
                auto& node = nodes.at(id);
                node.force = node.force + f * half;
                node.df = node.df + df * half;
            }
            out.edges.push_back({e.edge, save(dx), save(dv), save(du), save(df)});
        }
        out.force = save(total);
        out.moment = save(moment);
        out.power = save(power);
    }
    void transfer() {
        const auto map = in.mapping->motion();
        Interval explicit_power;
        std::map<DofId, Interval> generalized;
        for (const auto& vertex : linearization.vertices) {
            p1::check(stop);
            const auto& p = nodes.at(vertex.point);
            out.vertices.push_back({vertex.point, save(p.df)});
            explicit_power = explicit_power + dot(p.explicit_rate, p.force) +
                             dot(vector(map.explicit_rate[p.row]), p.df);
            for (Ord k = 0; k < 3; ++k) {
                const auto row = 3 * p.row + k;
                for (auto i = map.offsets[row]; i < map.offsets[row + 1]; ++i) {
                    const auto& a = map.jacobian[static_cast<Ord>(i)];
                    auto& q = generalized[a.column];
                    q = q + scalar(a.coefficient) * p.df[k];
                }
            }
        }
        for (const auto& [key, value] : dj) {
            const auto [point, axis, dof] = key;
            auto& q = generalized[dof];
            q = q + value * nodes.at(point).force[axis];
        }
        out.explicit_power = save(explicit_power);
        Interval mapped = explicit_power;
        for (Ord i = 0; i < map.dofs.size(); ++i) {
            const auto& x = map.dofs[i];
            const auto q = generalized[x.id];
            out.generalized.push_back({x.id, save(q)});
            mapped = mapped + scalar(x.velocity) * q +
                     dofs.at(x.id) * recover(linearization.generalized[i].force);
        }
        require(!(mapped.high < power.low || power.high < mapped.low), Code::PrecisionUnresolved);
    }
};
} // namespace

std::vector<TransportVector>
endpoint::position_action(const UnsteadyInput& input, const UnsteadySolution& state,
                          const Factor& lu, std::span<const MaterialPosition> dx,
                          const UnsteadyLimits& limits, P1Usage& usage, std::stop_token stop) {
    p1::check(stop);
    require(state.parent == input.parent && state.mapping == input.mapping, Code::StaleGeneration);
    std::vector<BoundMotion> zero_nodes;
    std::vector<Station> stations;
    std::vector<DofMotion> coordinates;
    std::vector<InitialRate> initial;
    for (const auto& p : input.bound->topology().input().points)
        if (!p.alias_of)
            zero_nodes.push_back({p.id, {}, {}});
    for (const auto& p : input.mapping->motion().dofs)
        coordinates.push_back({p.id, {}});
    for (const auto& s : input.stations)
        stations.push_back({s.face, {}, {}, {}, {}});
    for (const auto& r : input.initial)
        initial.push_back({r.face, {}});
    const UnsteadyDirection d{input.parent,
                              input.mapping,
                              FixedHistory{},
                              zero_nodes,
                              coordinates,
                              {},
                              stations,
                              dx,
                              initial,
                              {},
                              {},
                              {},
                              {},
                              EliminateCirculation{}};
    UnsteadyTangent scratch{};
    Action action(input, d, limits, stop, scratch, state, usage);
    action.history();
    action.geometry();
    action.equations(lu, true, limits.velocity_scale);
    action.transport(true);
    std::vector<TransportVector> result;
    result.reserve(scratch.transport.size());
    for (const auto& p : scratch.transport)
        result.push_back(p.residual);
    return result;
}
namespace {
bool words_equal(WordPair a, WordPair b) {
    const auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
    return bits(a.hi) == bits(b.hi) && bits(a.lo) == bits(b.lo);
}
bool position_equal(const Position& a, const Position& b) {
    return std::ranges::equal(a, b, words_equal);
}
// The same PG endpoint can rebuild its checked snapshots with new
// owners. Check the complete topology and the packed map, including
// zero signs and low words. Velocities are derived from these entries.
bool same_motion(const Kinematics& a, const Kinematics& b, std::stop_token stop) {
    const auto x = a.motion(), y = b.motion();
    return std::ranges::equal(x.offsets, y.offsets) &&
           std::ranges::equal(x.explicit_rate, y.explicit_rate, position_equal) &&
           std::ranges::equal(x.dofs, y.dofs,
                              [&](const Dof& p, const Dof& q) {
                                  p1::check(stop);
                                  return p.id == q.id && p.unit == q.unit && p.basis == q.basis &&
                                         p.version == q.version &&
                                         words_equal(p.velocity, q.velocity);
                              }) &&
           std::ranges::equal(
               x.jacobian, y.jacobian, [&](const Derivative& p, const Derivative& q) {
                   p1::check(stop);
                   return p.column == q.column && words_equal(p.coefficient, q.coefficient);
               });
}
bool same_limits(const UnsteadyLimits& x, const UnsteadyLimits& y) {
    const auto values = [](const UnsteadyLimits& a) {
        const auto& g = a.growth;
        const auto& s = g.scatter;
        return std::tie(a.max_panels, a.probe_steps, a.matrix_absolute, a.velocity_scale,
                        a.output_width, a.fixed_replay_bytes, g.material_points,
                        g.geometry.node_pairs, g.geometry.facet_pairs, g.velocity_width,
                        g.birth_width, g.history_width, g.birth_tolerance, g.history_tolerance,
                        s.velocity, s.jvp, s.point_dual, s.strength_dual, s.radius_dual,
                        s.local.precision, s.local.basis_width, s.local.derivative_width);
    };
    const auto& a = x.growth.scatter.local.budget;
    const auto& b = y.growth.scatter.local.budget;
    return values(x) == values(y) && a.has_value() == b.has_value() &&
           (!a || (a->mode == b->mode && a->capacity == b->capacity));
}
} // namespace
numeric::Result<NormalTangent> normal_tangent(const WakeGrowth::Owner& wake, Position wind,
                                              std::span<const Station> stations,
                                              const NormalDirection& d, UnsteadyLimits limits,
                                              std::stop_token stop) noexcept try {
    p1::check(stop);
    require(wake && std::isfinite(limits.output_width) && limits.output_width >= 0);
    require(position_equal(wake->wind(), wind), Code::StaleGeneration);
    const auto n = wake->circulation().size();
    const auto& top = wake->geometry()->topology();
    require(n && n == stations.size() && n == d.stations.size() && n == d.circulation.size());
    require(n <= limits.max_panels && wake->rows().size() <= limits.growth.material_points,
            Code::ResourceExceeded);
    require(d.material.size() == wake->rows().size() &&
            d.bound.size() <= top.input().points.size() &&
            d.released.size() == wake->bands().size() - top.trailing().size());
    NormalTangent out{};
    Ord contours = 0;
    for (const auto& facet : top.facets()) {
        p1::check(stop);
        if (std::holds_alternative<Bound>(facet.role))
            ++contours;
    }
    const auto plan = plan_p1(contours, top.facets().size() - contours, n);
    if (!plan)
        return std::unexpected(plan.error());
    p1::admit(*plan, limits.growth.scatter.local.budget);
    out.usage.reservation = *plan;
    Block block(*wake);
    for (const auto& x : d.bound) {
        p1::check(stop);
        require(block.dx.emplace(x.point, x.direction).second);
    }
    std::map<Material, Position> positions;
    for (const auto& x : d.material) {
        p1::check(stop);
        require(positions.emplace(x.id, x.position).second);
    }
    for (const auto& r : wake->rows()) {
        p1::check(stop);
        require(block.dx.emplace(r.vertex, positions.at(r.id)).second);
    }
    Coefficients gamma;
    for (auto x : d.circulation) {
        p1::check(stop);
        require(gamma.emplace(x.face, x.delta).second);
    }
    std::map<Band, WordPair> mu;
    for (auto x : d.released) {
        p1::check(stop);
        require(mu.emplace(Band{x.trailing, x.epoch}, x.mu).second);
    }
    // The attached trace shares a signed column with the bound face.
    // Populate only the independent columns, leaving all base values intact.
    block.build(gamma, mu, stop);
    std::map<FaceId, const Station*> ds;
    for (const auto& x : d.stations) {
        p1::check(stop);
        require(ds.emplace(x.face, &x).second);
    }
    const auto flow = vector(wind);
    Induction action{limits, stop, out.usage, {}, {}};
    out.rows.reserve(n);
    for (const auto& s : stations) {
        p1::check(stop);
        const auto dg = block.circulation(s.face);
        const auto r = station_row(s, *ds.at(s.face), flow, {}, stop);
        ds.erase(s.face);
        const auto value = action.residual(block, s, r);
        out.rows.push_back({s.face, dg, action.save(value), action.save(r.dn)});
    }
    p1::check(stop);
    return out;
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "normal.tangent"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "normal.tangent.storage"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "normal.tangent.size"));
} catch (const std::out_of_range&) {
    return std::unexpected(numeric::Failure(Code::InvalidInput, "normal.tangent.identity"));
} catch (...) {
    return std::unexpected(
        numeric::Failure(Code::PrecisionUnresolved, "normal.tangent.arithmetic"));
}
struct FixedTangentPoint::State {
    endpoint::Request request;
    GeometryKey geometry;
    UnsteadyLimits limits;
    std::vector<Station> stations;
    std::vector<MaterialPosition> positions;
    UnsteadySolution value;
    endpoint::Factor factor;
    FixedScatterTerms scatter_terms;
    bool matches(const UnsteadyInput& x, const UnsteadyLimits& cap, const GeometryKey& key,
                 std::stop_token stop) const {
        const auto& w = *value.parent;
        return x.parent == value.parent && x.model.value == w.model().id.value &&
               x.input_revision == w.model().input_revision &&
               x.epoch == value.candidate->epoch() &&
               x.window->intervals == w.material_epoch().value && x.density == value.density &&
               position_equal(x.wind, value.wind) && position_equal(x.origin, value.origin) &&
               same_limits(limits, cap) && geometry == key &&
               &x.mapping->topology() == &x.bound->topology() &&
               same_motion(*x.mapping, *value.mapping, stop) &&
               std::ranges::equal(x.stations, stations,
                                  [&](const Station& a, const Station& b) {
                                      p1::check(stop);
                                      return a.face == b.face &&
                                             position_equal(a.location, b.location) &&
                                             position_equal(a.chord_tangent, b.chord_tangent) &&
                                             position_equal(a.span_tangent, b.span_tangent) &&
                                             position_equal(a.surface_velocity, b.surface_velocity);
                                  }) &&
               std::ranges::equal(x.positions, positions,
                                  [&](const MaterialPosition& a, const MaterialPosition& b) {
                                      p1::check(stop);
                                      return a.id == b.id && position_equal(a.position, b.position);
                                  });
    }
};
numeric::Result<UnsteadyTangent>
linearize_unsteady(const UnsteadyInput& input, const UnsteadyDirection& d, UnsteadyLimits limits,
                   double residual_scale, std::stop_token stop, FixedTangentPoint* point) noexcept
    try {
    p1::check(stop);
    require(d.mapping == input.mapping && d.parent == input.parent, Code::StaleGeneration);
    require(std::isfinite(residual_scale) && residual_scale > 0);
    const bool implicit = std::holds_alternative<EliminateCirculation>(d.circulation);
    const auto request = implicit ? endpoint::Request::Implicit : endpoint::Request::Explicit;
    const bool save = point && input.window && input.parent && input.mapping && input.bound &&
                      input.parent->epoch().value && input.initial.empty();
    const FixedTangentPoint::State* cached = nullptr;
    GeometryKey key{};
    if (save) {
        const auto identified = identify(input.bound, input.parent->model().radius, {}, stop);
        if (!identified)
            return std::unexpected(identified.error());
        key = *identified;
        // Explicit and implicit directions have different P1 reservations.
        if (point->state_ && point->state_->request == request &&
            point->state_->matches(input, limits, key, stop))
            cached = point->state_.get();
    }
    // Factor directly into its final storage, avoiding a second dense LU.
    auto pending = save && !cached ? std::make_shared<FixedTangentPoint::State>() : nullptr;
    endpoint::Factor scratch;
    // Explicit columns need the solved value but never solve for dGamma.
    auto& lu = pending && implicit ? pending->factor : scratch;
    UnsteadyTangent result{};
    if (cached) {
        result.value = cached->value;
        result.value.mapping = input.mapping;
        // Reserve the complete original program. Count only P1 calls
        // made by this action, never those made by a previous direction.
        result.value.usage = P1Usage{result.value.usage.reservation};
    } else {
        auto solved = endpoint::factor(input, limits, stop, request, lu);
        if (!solved)
            return std::unexpected(solved.error());
        result.value = std::move(*solved);
        if (pending) {
            pending->request = request;
            pending->geometry = key;
            pending->limits = limits;
            pending->stations.assign(input.stations.begin(), input.stations.end());
            pending->positions.assign(input.positions.begin(), input.positions.end());
            pending->value = result.value;
        }
    }
    Action action(input, d, limits, stop, result, result.value, result.value.usage);
    action.history();
    action.geometry();
    // Never overlap two arrays under one owner allowance on a cache miss.
    if (pending && input.parent->model().transport == Transport::Free &&
        !(limits.fixed_replay_bytes && point->state_)) {
        const auto& wake = *result.value.candidate;
        const auto facets = wake.geometry()->topology().facets().size();
        if (facets == input.parent->geometry()->topology().facets().size()) {
            auto n = p1::checked_add(wake.rows().size(), wake.front().size());
            for (const auto& row : wake.rows()) {
                p1::check(stop);
                if (row.stencil == Stencil::Birth || row.stencil == Stencil::Trapezoid)
                    n = p1::checked_add(n, 1);
            }
            pending->scatter_terms.prepare(result.value.usage.reservation, facets, n,
                                           result.value.edges.size(), result.value.rows.size(),
                                           limits.fixed_replay_bytes);
            action.terms = FixedScatterTerms::Cursor(pending->scatter_terms);
        }
    } else if (cached) {
        action.terms = FixedScatterTerms::Cursor(cached->scatter_terms);
    }
    action.equations(cached ? cached->factor : lu, implicit, residual_scale);
    action.transport();
    action.loads();
    action.transfer();
    p1::check(stop);
    if (cached) {
        // Check even the logical sum of the value and this direction
        // against the cold reservation without reporting old work twice.
        auto total = cached->value.usage;
        p1::combine(total, result.value.usage);
    }
    if (pending)
        point->state_ = std::move(pending);
    return result;
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "unsteady.tangent"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "unsteady.tangent.storage"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "unsteady.tangent.size"));
} catch (const std::out_of_range&) {
    return std::unexpected(numeric::Failure(Code::InvalidInput, "unsteady.tangent.owner"));
} catch (...) {
    return std::unexpected(
        numeric::Failure(Code::PrecisionUnresolved, "unsteady.tangent.arithmetic"));
}
} // namespace uvlas::aero::detail
