#include "aero/wing.hpp"

#include "aero/contour_interval.hpp"
#include "aero/steady_strips.hpp"

#include <Eigen/LU>

#include <map>
#include <new>
#include <stdexcept>

namespace uvlas::aero::detail {
namespace {
using namespace contour;
using Count = std::uint64_t;
using Ord = std::size_t;
using numeric::Code;
using numeric::Failure;
using numeric::Index;
void check(std::stop_token stop) {
    require(!stop.stop_requested(), Code::Cancelled);
}
Count add(Count a, Count b) {
    require(a <= std::numeric_limits<Count>::max() - b, Code::ResourceExceeded);
    return a + b;
}
Count mul(Count a, Count b) {
    require(!a || b <= std::numeric_limits<Count>::max() / a, Code::ResourceExceeded);
    return a * b;
}
struct Vertex {
    Ord row;
    Vec position, velocity, force;
    bool bound;
};
struct Column {
    Ord index;
    int sign;
};
struct Filament {
    EdgeId id;
    Ord first, last;
    Vec direction;
    bool load;
    std::vector<Column> columns;
    Range strength;
};
struct Endpoint {
    Vec local;
    Range distance;
};
struct Row {
    Vec location, normal;
    Range rhs;
};
enum class Task { Solve, RetainedRowsOnly, RetainedLoads };
WingCost plan(const WingInput& in, Task task = Task::Solve) {
    require(in.geometry && in.mapping, Code::InvalidInput);
    const auto& top = in.geometry->topology();
    require(&in.mapping->topology() == &top, Code::StaleGeneration);
    const auto view = top.input();
    const Count n = in.stations.size(), p = view.points.size(), e = view.edges.size(),
                f = top.facets().size(), d = in.mapping->motion().dofs.size();
    require(n && n <= view.faces.size(), Code::InvalidInput);
    const Count collocations = task == Task::Solve ? mul(2, n) : n;
    const Count midpoints = task == Task::RetainedRowsOnly ? 0 : std::min(e, mul(n, 4));
    const Count queries = add(collocations, midpoints);
    // At most 2F-1 tree nodes, F narrow predicates, and one lookup
    // pass each through the edge, point and trailing ownership arrays.
    const Count probe =
        add(mul(3, f), add(add(p, e), add(view.faces.size(), top.trailing().size())));
    const Count nn = task == Task::Solve ? mul(n, n) : 0;
    const Count dense_work = mul(4, mul(nn, n));
    // Charge one dense matrix, a full LU copy, scratch and permutations.
    // Map node/allocator costs are forecasts, not portable hard bounds.
    Count workspace = add(mul(nn, 3 * sizeof(double)), mul(n, sizeof(Row) + sizeof(Range) + 256));
    workspace = add(workspace, mul(p, sizeof(Vertex) + sizeof(Endpoint) + 96));
    workspace = add(workspace, mul(e, sizeof(Filament) + sizeof(Vec) + 192));
    workspace = add(workspace, mul(f, 6 * sizeof(Column) + 256));
    workspace = add(workspace, mul(d, sizeof(Range)));
    const Count output = add(add(mul(n, sizeof(WingRow)), mul(p, sizeof(VertexLoad))),
                             add(mul(e, sizeof(EdgeLoad)), mul(d, sizeof(GeneralizedLoad))));
    require(add(workspace, output) <= static_cast<Count>(std::numeric_limits<Eigen::Index>::max()),
            Code::ResourceExceeded);
    return {workspace, output, queries, mul(queries, probe), mul(queries, e), dense_work};
}
void admit(const WingCost& need, const WingLimits& limits) {
    require(limits.admission == Admission::Estimate, Code::Unsupported);
    const auto& c = limits.capacity;
    require(need.workspace_bytes <= c.workspace_bytes && need.output_bytes <= c.output_bytes &&
                need.queries <= c.queries && need.query_steps <= c.query_steps &&
                need.edge_actions <= c.edge_actions && need.dense_work <= c.dense_work,
            Code::ResourceExceeded);
    for (double x : {limits.matrix_absolute, limits.load_width})
        require(std::isfinite(x) && x >= 0, Code::InvalidInput);
    require(std::isfinite(limits.velocity_scale) && limits.velocity_scale > 0, Code::InvalidInput);
}
Range speed(const Kinematics& mapping, Ord row) {
    const auto v = mapping.velocity(static_cast<Index>(row));
    if (!v)
        throw v.error();
    Range x;
    for (Ord i = 0; i < v->limbs.size(); ++i) {
        const auto limb = v->limbs[i];
        if (!limb)
            continue;
        const int exponent = 32 * (static_cast<int>(v->first) + static_cast<int>(i)) - 4296;
        const double y = std::ldexp(static_cast<double>(limb), exponent);
        x = x + rounded(y, y);
    }
    return v->sign < 0 ? -x : x;
}
struct Action {
    const WingInput& input;
    const WingLimits& limits;
    const std::stop_token stop;
    WingSolution& result;
    std::vector<Vertex> points;
    std::vector<Filament> filaments;
    std::vector<Endpoint> endpoints;
    std::vector<Vec> contributions;
    std::vector<Row> rows;
    Range core2;
    Count probe_steps;
    Vec wind;
    Action(const WingInput& in, const WingLimits& caps, std::stop_token token, WingSolution& out)
        : input(in),
          limits(caps),
          stop(token),
          result(out),
          core2(square(scalar(in.radius))),
          probe_steps(out.usage.query_steps / out.usage.queries),
          wind(vector(in.wind)) {
        require(scalar(in.radius).lo > 0 && std::isfinite(in.density) && in.density > 0,
                Code::InvalidInput);
        require(core2.lo > 0);
        result.usage.queries = result.usage.query_steps = result.usage.edge_actions = 0;
    }
    void prepare() {
        const auto& top = input.geometry->topology();
        const auto raw = top.input();
        std::map<PointId, Ord> point;
        points.reserve(raw.points.size());
        for (Ord i = 0; i < raw.points.size(); ++i) {
            check(stop);
            const auto& p = raw.points[i];
            if (p.alias_of)
                continue;
            point.emplace(p.id, points.size());
            Vec v;
            for (Ord k = 0; k < 3; ++k)
                v[k] = speed(*input.mapping, 3 * i + k);
            points.push_back({i, vector(p.current), v, {}, false});
        }
        std::map<FaceId, Station> stations;
        for (const auto& s : input.stations) {
            check(stop);
            require(stations.emplace(s.face, s).second, Code::InvalidInput);
        }
        std::map<FaceId, Column> columns;
        result.rows.reserve(stations.size());
        rows.reserve(stations.size());
        for (const auto& [id, s] : stations) {
            check(stop);
            const Vec area = cross(vector(s.chord_tangent), vector(s.span_tangent));
            require(norm2(area).hi > 0, Code::GeometryInvalid);
            const auto n = unit(area);
            columns.emplace(id, Column{rows.size(), 1});
            rows.push_back({vector(s.location), n, dot(vector(s.surface_velocity) - wind, n)});
            result.rows.push_back({s, 0, {}});
        }
        std::map<EdgeId, TrailingEdge> te;
        for (const auto& t : top.trailing()) {
            check(stop);
            te.emplace(t.wake_source.id, t);
        }
        Ord count = 0;
        for (const auto& face : raw.faces) {
            check(stop);
            if (std::holds_alternative<Bound>(face.role)) {
                ++count;
                require(stations.contains(face.id), Code::InvalidInput);
            }
        }
        require(count == rows.size(), Code::InvalidInput);
        for (const auto& facet : top.facets()) {
            check(stop);
            if (std::holds_alternative<Bound>(facet.role)) {
                for (auto vertex : facet.vertices)
                    points[point.at(vertex)].bound = true;
                continue;
            }
        }
        steady_strips(top, stop, [&](FaceId face, const TrailingEdge& t) {
            columns.emplace(face, Column{columns.at(t.bound_face).index, t.transfer});
        });
        // Sum oriented integer incidences before roundoff. A physical
        // load edge survives even if all solved strengths cancel.
        struct Incidence {
            bool bound{}, wake{};
            std::map<Ord, Index> multiplicity;
        };
        std::map<EdgeId, Incidence> incidences;
        for (const auto& facet : top.facets()) {
            check(stop);
            auto column = columns.at(facet.face);
            for (Ord k = 0; k < 3; ++k) {
                if ((facet.child == Child::First && k == 0) ||
                    (facet.child == Child::Second && k == 2))
                    continue;
                auto [id, orientation] = facet.induction[k];
                auto& use = incidences[id];
                if (std::holds_alternative<Bound>(facet.role))
                    use.bound = true;
                else
                    use.wake = true;
                use.multiplicity[column.index] += orientation * column.sign;
            }
        }
        std::map<EdgeId, CanonicalEdge> owners;
        for (auto edge : top.edge_owners()) {
            check(stop);
            owners.emplace(edge.id, edge);
        }
        filaments.reserve(incidences.size());
        for (const auto& [id, use] : incidences) {
            check(stop);
            const auto& edge = owners.at(id);
            const auto a = point.at(edge.first), b = point.at(edge.last);
            const bool load = use.bound && !te.contains(id);
            require(!load || !use.wake, Code::Unsupported);
            Filament line{id, a, b, points[b].position - points[a].position, load, {}, {}};
            line.columns.reserve(use.multiplicity.size());
            for (const auto& [i, weight] : use.multiplicity) {
                if (!weight)
                    continue;
                require(weight >= -1 && weight <= 1, Code::GeometryInvalid);
                line.columns.push_back({i, static_cast<int>(weight)});
            }
            require(!te.contains(id) || line.columns.empty(), Code::GeometryInvalid);
            if (line.load || !line.columns.empty())
                filaments.push_back(std::move(line));
        }
        endpoints.resize(points.size());
        contributions.resize(filaments.size());
    }
    void qualify(ContourSample sample, const Vec& x) {
        check(stop);
        auto result_probe = input.geometry->qualify(sample, probe_steps, stop);
        if (!result_probe)
            throw result_probe.error().failure;
        auto& usage = result.usage;
        ++usage.queries;
        usage.query_steps += result_probe->nodes + result_probe->facets + result_probe->lookups;
        for (Ord i = 0; i < points.size(); ++i) {
            check(stop);
            auto& v = endpoints[i];
            v.local = x - points[i].position;
            v.distance = root(norm2(v.local) + core2);
        }
    }
    Vec kernel(const Filament& e) {
        check(stop);
        ++result.usage.edge_actions;
        const auto& a = endpoints[e.first];
        const auto& b = endpoints[e.last];
        return line(e.direction, a.local, b.local, a.distance, b.distance, core2);
    }
    Vec velocity(std::optional<EdgeId> midpoint) {
        Ord count = 0;
        for (const auto& e : filaments) {
            if (midpoint == e.id)
                continue;
            contributions[count++] = kernel(e) * e.strength;
        }
        while (count > 1) {
            Ord next = 0;
            for (Ord i = 0; i < count; i += 2)
                contributions[next++] =
                    i + 1 < count ? contributions[i] + contributions[i + 1] : contributions[i];
            count = next;
        }
        return count ? contributions.front() : Vec{};
    }
    void collocate(Ord i) {
        const auto& station = result.rows[i].station;
        qualify(InteriorSample{station.face, station.location}, rows[i].location);
    }
    void solve() {
        const auto n = static_cast<Eigen::Index>(rows.size());
        Eigen::MatrixXd matrix(n, n);
        Eigen::VectorXd rhs(n);
        std::vector<Range> row(rows.size());
        for (Ord i = 0; i < rows.size(); ++i) {
            collocate(i);
            std::ranges::fill(row, Range{});
            for (const auto& e : filaments) {
                const auto coefficient = dot(rows[i].normal, kernel(e));
                for (auto c : e.columns)
                    row[c.index] = row[c.index] + (c.sign > 0 ? coefficient : -coefficient);
            }
            const auto r = static_cast<Eigen::Index>(i);
            for (Ord j = 0; j < rows.size(); ++j) {
                const auto x = row[j];
                const auto center = std::midpoint(x.lo, x.hi);
                require((x - Range(center)).magnitude() <= limits.matrix_absolute);
                matrix(r, static_cast<Eigen::Index>(j)) = center;
            }
            rhs[r] = std::midpoint(rows[i].rhs.lo, rows[i].rhs.hi);
        }
        check(stop);
        Eigen::FullPivLU<Eigen::MatrixXd> lu(matrix);
        require(lu.isInvertible(), Code::FactorizationFailed);
        Eigen::VectorXd solution = lu.solve(rhs);
        require(solution.allFinite(), Code::LinearUnconverged);
        for (Ord i = 0; i < rows.size(); ++i)
            result.rows[i].circulation = solution[static_cast<Eigen::Index>(i)];
        residual(true);
    }
    void residual(bool solved) {
        for (auto& e : filaments) {
            check(stop);
            for (auto c : e.columns)
                e.strength = e.strength + Range(c.sign * result.rows[c.index].circulation);
        }
        const auto bound = (Range(1e-11) * Range(limits.velocity_scale)).lo;
        for (Ord i = 0; i < rows.size(); ++i) {
            collocate(i);
            auto r = dot(rows[i].normal, velocity(std::nullopt)) - rows[i].rhs;
            if (solved)
                require(r.magnitude() <= bound, Code::LinearUnconverged);
            result.rows[i].residual = enclose(r, limits.load_width);
        }
    }
    void loading() {
        const auto raw = input.geometry->topology().input();
        const auto width = limits.load_width;
        const auto half = Range(.5);
        const auto origin = vector(input.origin);
        Vec total{}, moment{};
        Range power;
        result.edges.reserve(filaments.size());
        for (const auto& e : filaments) {
            if (!e.load)
                continue;
            auto& a = points[e.first];
            auto& b = points[e.last];
            const Vec x = (a.position + b.position) * half, v = (a.velocity + b.velocity) * half;
            qualify(MidpointSample{e.id}, x);
            const auto induced = velocity(e.id);
            const auto force =
                cross(wind + induced - v, e.direction) * (Range(input.density) * e.strength);
            result.edges.push_back({e.id, raw.points[a.row].id, raw.points[b.row].id,
                                    enclose(induced, width), enclose(force, width)});
            a.force = a.force + force * half;
            b.force = b.force + force * half;
            total = total + force;
            moment = moment + cross(x - origin, force);
            power = power + dot(v, force);
        }
        result.force = enclose(total, width);
        result.moment = enclose(moment, width);
        result.power = enclose(power, width);
        const auto map = input.mapping->motion();
        std::vector<Range> generalized(map.dofs.size());
        Range explicit_power;
        result.vertices.reserve(points.size());
        for (const auto& p : points) {
            check(stop);
            if (!p.bound)
                continue;
            result.vertices.push_back({raw.points[p.row].id, enclose(p.force, width)});
            explicit_power = explicit_power + dot(vector(map.explicit_rate[p.row]), p.force);
            for (Ord k = 0; k < 3; ++k) {
                const auto row = 3 * p.row + k;
                for (auto i = map.offsets[row]; i < map.offsets[row + 1]; ++i) {
                    check(stop);
                    const auto& entry = map.jacobian[static_cast<Ord>(i)];
                    const auto it = std::ranges::lower_bound(map.dofs, entry.column, {}, &Dof::id);
                    auto& load = generalized[static_cast<Ord>(it - map.dofs.begin())];
                    load = load + scalar(entry.coefficient) * p.force[k];
                }
            }
        }
        result.explicit_power = enclose(explicit_power, width);
        result.generalized.reserve(generalized.size());
        Range mapped_power = explicit_power;
        for (Ord i = 0; i < generalized.size(); ++i) {
            check(stop);
            result.generalized.push_back({map.dofs[i].id, enclose(generalized[i], width)});
            mapped_power = mapped_power + scalar(map.dofs[i].velocity) * generalized[i];
        }
        require(mapped_power.lo <= power.hi && power.lo <= mapped_power.hi);
    }
};
numeric::Result<WingSolution> retained(const WingInput& in, std::span<const WingRow> fixed,
                                       WingLimits limits, std::stop_token stop, Task task) noexcept
    try {
    check(stop);
    const auto cost = plan(in, task);
    admit(cost, limits);
    contour::environment();
    WingSolution out{};
    out.usage = cost;
    out.geometry = in.geometry;
    out.mapping = in.mapping;
    out.wind = in.wind;
    out.origin = in.origin;
    out.radius = in.radius;
    out.density = in.density;
    Action action(in, limits, stop, out);
    action.prepare();
    require(fixed.size() == out.rows.size(), Code::StaleGeneration);
    for (Ord i = 0; i < fixed.size(); ++i) {
        check(stop);
        require(fixed[i].station.face == out.rows[i].station.face, Code::StaleGeneration);
        require(std::isfinite(fixed[i].circulation), Code::Nonfinite);
        out.rows[i].circulation = fixed[i].circulation;
    }
    action.residual(false);
    if (task == Task::RetainedLoads)
        action.loading();
    check(stop);
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code c) {
    return std::unexpected(Failure(c, "wing.retained"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "wing.retained.alloc"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "wing.retained.size"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "wing.retained.input"));
}
} // namespace

numeric::Result<WingCost> plan_wing(const WingInput& in) noexcept {
    try {
        return plan(in);
    } catch (Code code) {
        return std::unexpected(Failure(code, "mapped wing plan"));
    }
}
numeric::Result<WingCost> plan_retained_loads(const WingInput& in) noexcept {
    try {
        return plan(in, Task::RetainedLoads);
    } catch (Code code) {
        return std::unexpected(Failure(code, "wing.retained.plan"));
    }
}
numeric::Result<RetainedRows> retained_residual(const WingInput& in, std::span<const WingRow> fixed,
                                                WingLimits limits, std::stop_token stop) noexcept {
    auto out = retained(in, fixed, limits, stop, Task::RetainedRowsOnly);
    if (!out)
        return std::unexpected(out.error());
    return RetainedRows{std::move(out->rows), out->usage};
}
numeric::Result<WingSolution> retained_loads(const WingInput& in, std::span<const WingRow> fixed,
                                             WingLimits limits, std::stop_token stop) noexcept {
    return retained(in, fixed, limits, stop, Task::RetainedLoads);
}
numeric::Result<WingSolution> solve_wing(const WingInput& in, WingLimits limits,
                                         std::stop_token stop) noexcept {
    try {
        check(stop);
        const auto cost = plan(in);
        admit(cost, limits);
        contour::environment();
        WingSolution result{};
        result.geometry = in.geometry;
        result.mapping = in.mapping;
        result.usage = cost;
        result.wind = in.wind;
        result.origin = in.origin;
        result.radius = in.radius;
        result.density = in.density;
        Action action(in, limits, stop, result);
        action.prepare();
        action.solve();
        action.loading();
        check(stop);
        return result;
    } catch (const Failure& f) {
        return std::unexpected(f);
    } catch (Code c) {
        return std::unexpected(Failure(c, "mapped wing"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "mapped wing allocation"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "mapped wing storage"));
    } catch (...) {
        return std::unexpected(Failure(Code::InvalidInput, "mapped wing input"));
    }
}
} // namespace uvlas::aero::detail
