#include "aero/p1_meter.hpp"
#include "aero/p1_motion.hpp"
#include "aero/unsteady_factor.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <new>
#include <set>
#include <stdexcept>

namespace uvlas::aero::detail {
namespace {
using namespace p1vector;
using Ord = std::size_t;
using Count = std::uint64_t;

template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
struct Node {
    Ord row;
    V x, v, force;
};
struct Equation {
    Station station;
    V normal, relative;
    Interval rate;
};
V induced(const ScatterResult& result) {
    return {recover(result.velocity[0].real), recover(result.velocity[1].real),
            recover(result.velocity[2].real)};
}

struct Endpoint {
    const UnsteadyInput& in;
    const UnsteadyLimits& limits;
    std::stop_token stop;
    UnsteadySolution& out;
    const Topology& bound;
    const V wind, origin;
    const Interval density, h;
    std::map<FaceId, Ord> index;
    std::vector<Equation> equations;
    std::vector<BoundStrength> gamma;
    std::vector<Motion> motions;
    std::map<PointId, Node> nodes;
    std::map<EdgeId, CanonicalEdge> edges;
    std::map<EdgeId, Interval> strength;
    V total{}, moment{};
    Interval power;

    Endpoint(const UnsteadyInput& input, const UnsteadyLimits& settings, std::stop_token token,
             UnsteadySolution& solution)
        : in(input),
          limits(settings),
          stop(token),
          out(solution),
          bound(input.bound->topology()),
          wind(vector(input.wind)),
          origin(vector(input.origin)),
          density(scalar(input.density)),
          h(scalar(input.parent->model().step)) {}
    P1Enclosure save(const Interval& value) const {
        return p1::enclose(value, Interval(1), P1Precision::TwoWord, limits.output_width);
    }
    EnclosedVector save(const V& value) const {
        return {save(value[0]), save(value[1]), save(value[2])};
    }
    void prepare(endpoint::Request request) {
        const auto raw = bound.input();
        const auto n = raw.faces.size();
        require(n && n == in.stations.size() && density.low.m > 0);
        require(n <= limits.max_panels &&
                    p1::checked_product(n, n) <=
                        static_cast<Count>(std::numeric_limits<Eigen::Index>::max()) /
                            sizeof(double),
                Code::ResourceExceeded);
        require(in.initial.size() == (in.parent->epoch().value ? 0 : n));
        std::map<FaceId, Station> stations;
        for (const auto& s : in.stations)
            require(stations.emplace(s.face, s).second);
        for (const auto& face : raw.faces)
            require(stations.contains(face.id) && std::holds_alternative<Bound>(face.role));
        for (const auto& [id, s] : stations) {
            p1::check(stop);
            const auto a = cross(vector(s.chord_tangent), vector(s.span_tangent));
            const auto norm2 = dot(a, a);
            require(norm2.low.m > 0, Code::GeometryInvalid);
            const auto normal = a * (Interval(1) / p1::square_root(norm2, stop));
            equations.push_back({s, normal, wind - vector(s.surface_velocity), {}});
            index.emplace(id, gamma.size());
            gamma.push_back({id, {}});
        }
        std::set<EdgeId> trailing;
        for (const auto& t : bound.trailing())
            trailing.insert(t.wake_source.id);
        for (const auto& f : bound.facets())
            for (Ord k = 0; k < 3; ++k) {
                if ((f.child == Child::First && k == 0) || (f.child == Child::Second && k == 2))
                    continue;
                const auto edge = f.induction[k].id;
                if (!trailing.contains(edge))
                    strength.try_emplace(edge);
            }
        for (auto e : bound.edge_owners())
            if (strength.contains(e.id))
                edges.try_emplace(e.id, e);
        const auto m = bound.trailing().size();
        const auto wake = p1::checked_product(
            2, p1::checked_product(m, in.window
                                          ? in.window->intervals
                                          : p1::checked_add(in.parent->material_epoch().value, 1)));
        Count queries = p1::checked_add(p1::checked_product(4, n), edges.size());
        if (in.parent->model().transport == Transport::Free) {
            const auto targets = p1::checked_add(in.positions.size(), bound.attached().size());
            queries = p1::checked_add(queries, p1::checked_product(2, targets));
        }
        if (request != endpoint::Request::Value) {
            const Count passes = request == endpoint::Request::Implicit ? 2 : 1;
            queries = p1::checked_add(queries, p1::checked_product(passes, n));
            queries = p1::checked_add(queries, edges.size());
            if (in.parent->model().transport == Transport::Free) {
                // All inherited free points also need the old field on their
                // first trapezoid, in addition to the current and old TE.
                if (in.parent->free_intervals() && !in.parent->epoch().value) {
                    require(in.positions.size() >= bound.attached().size());
                    queries =
                        p1::checked_add(queries, in.positions.size() - bound.attached().size());
                }
                // Charge parent calls at the larger current facet count.
                queries = p1::checked_add(queries, in.positions.size());
                queries = p1::checked_add(queries, p1::checked_product(2, bound.attached().size()));
            }
        }
        out.usage.reservation = take(plan_p1(bound.facets().size(), wake, queries));
        p1::admit(out.usage.reservation, limits.growth.scatter.local.budget);
        for (Ord i = 0; i < raw.points.size(); ++i) {
            p1::check(stop);
            const auto& p = raw.points[i];
            if (!p.alias_of)
                nodes.emplace(p.id, Node{i, vector(p.current), current_speed(*in.mapping, i), {}});
        }
        out.parent = in.parent;
        out.mapping = in.mapping;
        out.origin = in.origin;
        out.wind = in.wind;
        out.density = in.density;
        out.initial.assign(in.initial.begin(), in.initial.end());
    }
    void rebuild() {
        const BoundFrame frame{in.bound, gamma, in.wind, in.epoch, in.model, in.input_revision};
        out.candidate = take(in.parent->trial(frame, in.positions, limits.growth, stop, in.window));
        p1::combine(out.usage, out.candidate->usage());
        motions.clear();
        for (const auto& p : out.candidate->geometry()->topology().input().points)
            if (!p.alias_of)
                motions.push_back({p.id, {}});
    }
    ScatterResult action(Source source, Ord axis, std::optional<FaceId> face,
                         std::optional<EdgeId> edge) {
        const auto& wake = *out.candidate;
        ScatterInput input{wake.geometry(),
                           {0},
                           source,
                           wake.model().radius,
                           wake.traces(),
                           wake.strengths(),
                           motions,
                           {},
                           FixedRadius{},
                           {},
                           edge};
        if (face) {
            input.free_direction = Position{};
            input.station = MappedStation{*face, limits.probe_steps};
            input.dual[axis].real = {1, 0};
        }
        auto result = take(scatter_p1(input, limits.growth.scatter, stop));
        p1::combine(out.usage, result.usage);
        return result;
    }
    Interval residual(const Equation& row, const ScatterResult& field) const {
        return dot(row.normal, row.relative + induced(field));
    }
    void solve(endpoint::Factor& lu) {
        // Set all bound columns (including the attached traces) to
        // zero. The remaining field is the known material wake only.
        rebuild();
        std::map<StrengthId, Ord> columns;
        for (const auto& trace : out.candidate->traces())
            if (const auto* b = std::get_if<BoundColumn>(&trace.columns))
                require(columns.emplace(b->column.id, index.at(trace.face)).second);
        require(columns.size() == gamma.size());
        const auto n = static_cast<Eigen::Index>(gamma.size());
        Eigen::MatrixXd matrix(n, n);
        Eigen::VectorXd rhs(n);
        std::vector<Interval> row(gamma.size());
        for (Ord i = 0; i < gamma.size(); ++i) {
            const auto& r = equations[i];
            const auto k = static_cast<Eigen::Index>(i);
            std::ranges::fill(row, Interval{});
            for (Ord a = 0; a < 3; ++a) {
                const auto field = action(FreePoint{r.station.location}, a, r.station.face, {});
                if (a == 0)
                    rhs[k] = project(save(-residual(r, field)), limits.matrix_absolute);
                for (const auto& s : field.strengths) {
                    const auto it = columns.find(s.id);
                    if (it == columns.end())
                        continue;
                    auto& entry = row[it->second];
                    entry = entry + r.normal[a] * recover(s.gradient.real);
                }
            }
            for (Ord j = 0; j < gamma.size(); ++j)
                matrix(k, static_cast<Eigen::Index>(j)) =
                    project(save(row[j]), limits.matrix_absolute);
        }
        p1::check(stop);
        lu.compute(matrix);
        require(lu.isInvertible(), Code::FactorizationFailed);
        const Eigen::VectorXd solved = lu.solve(rhs);
        require(solved.allFinite(), Code::LinearUnconverged);
        for (Ord i = 0; i < gamma.size(); ++i)
            gamma[i].gamma = {solved[static_cast<Eigen::Index>(i)], 0};
        // Re-evaluate transport at the solution. Never transfer a
        // zero-column free velocity or append the same birth twice.
        rebuild();
    }
    void verify() {
        std::map<FaceId, Interval> old, prior;
        for (auto s : in.parent->circulation())
            old.emplace(s.face, scalar(s.gamma));
        if (!in.parent->epoch().value) {
            for (auto s : in.initial)
                require(prior.emplace(s.face, old.at(s.face) - h * scalar(s.rate)).second);
        } else {
            for (auto s : in.parent->prior_circulation())
                prior.emplace(s.face, scalar(s.gamma));
        }
        const auto threshold = scalar(1e-11) * scalar(limits.velocity_scale);
        for (Ord i = 0; i < gamma.size(); ++i) {
            auto& r = equations[i];
            const auto id = r.station.face;
            const auto field = action(FreePoint{r.station.location}, 0, id, {});
            const auto value = residual(r, field);
            require(!(threshold.low < absolute(value).high), Code::LinearUnconverged);
            const auto delta = scalar(gamma[i].gamma) - old.at(id);
            const auto previous = old.at(id) - prior.at(id);
            r.rate = (Interval(3) * delta - previous) / (Interval(2) * h);
            out.rows.push_back({{r.station, gamma[i].gamma.hi, save(value)}, save(r.rate)});
        }
    }
    void add(const V& position, const V& velocity, const V& force) {
        total = total + force;
        moment = moment + cross(position - origin, force);
        power = power + dot(velocity, force);
    }
    void loading() {
        const auto half = scalar(.5), third = Interval(1) / Interval(3);
        std::set<PointId> used;
        for (const auto& f : bound.facets()) {
            p1::check(stop);
            const auto j = index.at(f.face);
            for (auto e : f.induction) {
                auto it = strength.find(e.id);
                if (it != strength.end())
                    it->second = it->second + Interval(e.sign) * scalar(gamma[j].gamma);
            }
            auto& a = nodes.at(f.vertices[0]);
            auto& b = nodes.at(f.vertices[1]);
            auto& c = nodes.at(f.vertices[2]);
            const auto area = cross(b.x - a.x, c.x - a.x) * half;
            const auto x = (a.x + b.x + c.x) * third, v = (a.v + b.v + c.v) * third;
            const auto force = area * (density * equations[j].rate);
            add(x, v, force);
            out.triangles.push_back({f.face, f.id, save(x), save(area), save(force)});
            for (auto id : f.vertices) {
                used.insert(id);
                auto& node = nodes.at(id);
                node.force = node.force + force * third;
            }
        }
        for (const auto& [id, e] : edges) {
            p1::check(stop);
            auto& a = nodes.at(e.first);
            auto& b = nodes.at(e.last);
            const auto x = (a.x + b.x) * half, v = (a.v + b.v) * half;
            const auto u = induced(action(SourceEdge{id, {.5, 0}}, 0, {}, id));
            const auto force = cross(wind + u - v, b.x - a.x) * (density * strength.at(id));
            add(x, v, force);
            a.force = a.force + force * half;
            b.force = b.force + force * half;
            out.edges.push_back({{id, e.first, e.last, save(u), save(force)}, save(x)});
        }
        out.force = save(total);
        out.moment = save(moment);
        out.power = save(power);
        const auto map = in.mapping->motion();
        std::vector<Interval> generalized(map.dofs.size());
        Interval explicit_power;
        for (auto id : used) {
            p1::check(stop);
            const auto& p = nodes.at(id);
            out.vertices.push_back({id, save(p.force)});
            explicit_power = explicit_power + dot(vector(map.explicit_rate[p.row]), p.force);
            for (Ord k = 0; k < 3; ++k) {
                const auto row = 3 * p.row + k;
                for (auto i = map.offsets[row]; i < map.offsets[row + 1]; ++i) {
                    const auto& term = map.jacobian[static_cast<Ord>(i)];
                    const auto it = std::ranges::lower_bound(map.dofs, term.column, {}, &Dof::id);
                    auto& q = generalized[static_cast<Ord>(it - map.dofs.begin())];
                    q = q + scalar(term.coefficient) * p.force[k];
                }
            }
        }
        out.explicit_power = save(explicit_power);
        Interval mapped = explicit_power;
        for (Ord i = 0; i < generalized.size(); ++i) {
            out.generalized.push_back({map.dofs[i].id, save(generalized[i])});
            mapped = mapped + scalar(map.dofs[i].velocity) * generalized[i];
        }
        require(!(mapped.high < power.low || power.high < mapped.low), Code::PrecisionUnresolved);
    }
};
} // namespace
numeric::Result<UnsteadySolution> solve_unsteady(const UnsteadyInput& input, UnsteadyLimits limits,
                                                 std::stop_token stop) noexcept {
    endpoint::Factor lu;
    return endpoint::factor(input, limits, stop, endpoint::Request::Value, lu);
}
numeric::Result<UnsteadySolution> endpoint::factor(const UnsteadyInput& input,
                                                   UnsteadyLimits limits, std::stop_token stop,
                                                   Request request, Factor& lu) noexcept try {
    p1::check(stop);
    require(input.parent && input.bound && input.mapping);
    const auto& parent = *input.parent;
    require(!parent.shifted_window());
    if (input.window)
        require(input.window->intervals &&
                input.window->intervals == parent.material_epoch().value);
    require(&input.mapping->topology() == &input.bound->topology() &&
                input.epoch.value == p1::checked_add(parent.epoch().value, 1) &&
                input.model.value == parent.model().id.value &&
                input.input_revision == parent.model().input_revision,
            Code::StaleGeneration);
    require(std::isfinite(limits.matrix_absolute) && limits.matrix_absolute >= 0 &&
            std::isfinite(limits.velocity_scale) && limits.velocity_scale > 0 &&
            std::isfinite(limits.output_width) && limits.output_width >= 0);
    UnsteadySolution result{};
    Endpoint step(input, limits, stop, result);
    step.prepare(request);
    step.solve(lu);
    step.verify();
    step.loading();
    p1::check(stop);
    return result;
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "unsteady"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "unsteady.storage"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "unsteady.size"));
} catch (const std::out_of_range&) {
    return std::unexpected(numeric::Failure(Code::InvalidInput, "unsteady.owner"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "unsteady.arithmetic"));
}
} // namespace uvlas::aero::detail
