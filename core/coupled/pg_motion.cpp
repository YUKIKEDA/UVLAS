#include "coupled/measured_wing.hpp"
#include "coupled/pg_grid.hpp"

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
PgSample locate(const PgPartition& patch, const Q& s, const Q& t, grid::Work& work) {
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
} // namespace
namespace grid {
numeric::WordPair pack(const Q& x, Q& peak, const Q& limit) {
    const double a = x.convert_to<double>();
    if (!std::isfinite(a))
        throw Failure(Code::PrecisionUnresolved, "j1.pack");
    const Q rem = x - Q(a);
    const double b = rem.convert_to<double>();
    if (!std::isfinite(b))
        throw Failure(Code::PrecisionUnresolved, "j1.pack");
    const Q gap = abs(rem - Q(b));
    if (gap > limit)
        throw Failure(Code::PrecisionUnresolved, "j1.pack_width");
    peak = std::max(peak, gap);
    return {a, b};
}
namespace {
struct Sample {
    PgTriple position, chord, lateral, speed;
};
Sample sample(const Mesh& mesh, std::size_t p, std::span<const PgTriple> q,
              std::span<const PgTriple> velocity, Work& work) {
    const auto& rows = mesh.rows;
    const auto& sites = mesh.sites;
    const auto& geo = rows.geometry[p];
    if (geo.g != 1)
        throw Failure(Code::Unsupported, "j1.tangent.curved");
    const auto real = [](const PgRadical& x) -> Q { return x.a + x.b; };
    Sample result{};
    auto& [position, chord, lateral, speed] = result;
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
            const auto& v = q[i][j];
            position[j] += w * v;
            if (!velocity.empty())
                speed[j] += w * velocity[i][j];
            chord[j] += dc * v;
            lateral[j] += ds * v;
        }
    }
    return result;
}
} // namespace
void propagate(Variations& delta, const Mesh& mesh, const transfer::Widths& width, Work& work,
               std::span<const PgTriple> velocity) {
    const auto& rows = mesh.rows;
    const auto& sites = mesh.sites;
    if (delta.direction.size() != rows.columns ||
        (!velocity.empty() && velocity.size() != rows.columns))
        throw Failure(Code::InvalidInput, "j1.delta.columns");
    for (std::size_t p = 0; p < sites.size(); ++p) {
        const auto [position, chord, lateral, speed] =
            sample(mesh, p, delta.direction, velocity, work);
        aero::detail::Station st{{sites[p].id}, {}, {}, {}, {}};
        for (unsigned j = 0; j < 3; ++j) {
            if (sites[p].kind == transfer::Kind::Collocation)
                st.surface_velocity[j] = pack(speed[j], delta.error.speed, width.speed);
            st.location[j] = pack(position[j], delta.error.metres, width.metres);
            st.chord_tangent[j] = pack(chord[j], delta.error.tangent, width.tangent);
            st.span_tangent[j] = pack(lateral[j], delta.error.tangent, width.tangent);
        }
        if (sites[p].kind == transfer::Kind::Vertex) {
            if (!velocity.empty())
                delta.vertex_speed.push_back(speed);
            delta.points.push_back({{sites[p].id}, st.location, {}});
        } else
            delta.stations.push_back(st);
    }
}
Mesh build(const PgGlobalPatch& patch, PlateGrid a, unsigned intervals, const MappingLimits& limits,
           Work& work) {
    const std::uint64_t m = a.chordwise, n = a.spanwise;
    if (!m || !n || a.key.patch != patch.physical)
        throw Failure(Code::InvalidInput, "j1.grid");
    if (m + intervals + 1 >
        limits.bytes / (n + 1) /
            (sizeof(Point) + sizeof(Face) + sizeof(PgSample) + 4 * sizeof(Edge)))
        throw Failure(Code::ResourceExceeded, "j1.mesh");
    Mesh result{};
    auto& [points, faces, edges, trailing, sites, rows] = result;
    std::vector<PgSample> samples;
    const auto strips = m + intervals;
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
    for (std::uint64_t i = 0; i <= strips; ++i)
        for (std::uint64_t j = 0; j <= n; ++j) {
            work.tick();
            points.push_back({id(i, j), {patch.physical}, a.key.generation, {}, {}});
            if (i <= m)
                site(transfer::Kind::Vertex, id(i, j).value, i == m ? Q(1) : Q(4 * i + 1, 4 * m),
                     Q(j, n));
        }
    for (std::uint64_t i = 0; i < strips; ++i)
        for (std::uint64_t j = 0; j < n; ++j) {
            work.tick();
            const auto u = id(i, j), v = id(i, j + 1), w = id(i + 1, j + 1), z = id(i + 1, j);
            const FaceId face{i * n + j};
            Quad quad{{FacetId{2 * face.value}, FacetId{2 * face.value + 1}},
                      {u, v, w, z},
                      {edge(u, v), edge(v, w), edge(w, z), edge(z, u)},
                      edge(u, w)};
            if (!intervals && i + 1 == m)
                trailing.push_back({quad.boundary[2].id, 1});
            faces.push_back({face, i >= m ? Role{Wake{{j}}} : Role{Bound{}}, quad});
            if (i == m)
                trailing.push_back(quad.boundary[0]);
            else if (i < m)
                site(transfer::Kind::Collocation, face.value, Q(4 * i + 3, 4 * m),
                     Q(2 * j + 1, 2 * n));
        }
    rows = take(pg_samples(patch.transform, patch.frame, samples, limits.reference, limits.bytes,
                           work.stop));
    return result;
}
} // namespace grid
namespace {
Q exact(numeric::WordPair x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Failure(Code::Nonfinite, "j1.motion.word");
    return Q(x.hi) + Q(x.lo);
}
// Compare the actual discrete derivative J (packed dv) against the
// exact physical row. The fixed chart has no geometric delta J term.
void nodal_speed(MovingWing& out, const std::vector<PgTriple>& expected, const Q& limit,
                 grid::Work& w, mapping::MeasuredWing* fields) {
    const auto map = out.value.kinematics->motion();
    for (std::size_t p = 0; p < expected.size(); ++p)
        for (unsigned k = 0; k < 3; ++k) {
            w.tick();
            const auto row = 3 * p + k;
            Q actual = 0, base = 0;
            for (auto i = map.offsets[row]; i < map.offsets[row + 1]; ++i) {
                w.tick();
                const auto& entry = map.jacobian[static_cast<std::size_t>(i)];
                const auto& d = out.dofs.at(entry.column.value);
                if (d.id != entry.column)
                    throw Failure(Code::StaleGeneration, "j1.motion.column");
                const Q coefficient = exact(entry.coefficient);
                actual += coefficient * exact(d.velocity);
                if (fields) {
                    w.tick();
                    base += coefficient * exact(map.dofs[entry.column.value].velocity);
                }
            }
            const Q error = abs(actual - expected[p][k]);
            if (error > limit)
                throw Failure(Code::PrecisionUnresolved, "j1.motion.speed");
            out.direction_error.speed = std::max(out.direction_error.speed, error);
            if (fields) {
                auto& velocity = fields->surface_velocity.at(p);
                velocity.value[k] = base;
                velocity.direction += abs(expected[p][k]);
                velocity.direction_gap += error;
            }
        }
}
} // namespace
namespace grid {
std::pair<Q, Q> read(const aero::detail::P1Enclosure& x) {
    if (!std::isfinite(x.radius) || x.radius < 0 || x.exponent < -32768 || x.exponent > 32768)
        throw Failure(Code::PrecisionUnresolved, "j1.motion.enclosure");
    const auto power = boost::multiprecision::cpp_int(1)
                       << static_cast<unsigned>(std::abs(x.exponent));
    const Q scale = x.exponent < 0 ? Q(1, power) : Q(power);
    return {exact(x.center) * scale, Q(x.radius) * scale};
}
} // namespace grid
namespace {
PlateForces extract(const MovingWing& map, std::span<const aero::detail::VertexLoad> vertices,
                    std::span<const aero::detail::GeneralizedLoad> forces, grid::Work& w) {
    const auto n = map.value.kinematics->motion().dofs.size();
    const auto points = map.value.kinematics->topology().input().points;
    if (n % 3 != 0 || vertices.size() != points.size() || forces.size() != n ||
        map.value.error.coefficient < 0)
        throw Failure(Code::InvalidInput, "j1.motion.dimensions");
    // Independently replay the packed transpose on the vertex enclosures.
    // This fixed material map does not permit an extra delta J^T f term.
    const auto rows = map.value.kinematics->motion();
    PlateForces replay{PgValues(n / 3), PgValues(n / 3)};
    PgTriple correction{};
    for (std::size_t i = 0; i < points.size(); ++i) {
        w.tick();
        if (vertices[i].point != points[i].id)
            throw Failure(Code::InvalidInput, "j1.motion.vertex");
        for (unsigned k = 0; k < 3; ++k) {
            const auto [value, width] = grid::read(vertices[i].force[k]);
            const auto row = 3 * i + k;
            for (auto j = rows.offsets[row]; j < rows.offsets[row + 1]; ++j) {
                w.tick();
                const auto& term = rows.jacobian[static_cast<std::size_t>(j)];
                const auto column = term.column.value;
                if (column >= n || column % 3 != k)
                    throw Failure(Code::InvalidInput, "j1.motion.transpose");
                const Q c = exact(term.coefficient);
                replay.force[column / 3][k] += c * value;
                replay.width[column / 3][k] += abs(c) * width;
            }
            correction[k] += (abs(value) + width) * map.value.error.coefficient;
        }
    }
    PlateForces out{PgValues(n / 3), PgValues(n / 3)};
    for (std::size_t i = 0; i < n; ++i) {
        w.tick();
        if (forces[i].coordinate.value != i)
            throw Failure(Code::InvalidInput, "j1.motion.force");
        auto [value, width] = grid::read(forces[i].force);
        if (abs(value - replay.force[i / 3][i % 3]) > width + replay.width[i / 3][i % 3])
            throw Failure(Code::PrecisionUnresolved, "j1.motion.work");
        out.force[i / 3][i % 3] = std::move(value);
        out.width[i / 3][i % 3] = width + correction[i % 3];
    }
    return out;
}
PlateForces forces(const MovingWing& map, const aero::detail::UnsteadySolution& result,
                   grid::Work& work) {
    work.tick();
    if (!map.value.kinematics || map.value.kinematics != result.mapping || !result.parent ||
        map.value.key.model != result.parent->model().id.value)
        throw Failure(Code::StaleGeneration, "j1.motion.map");
    return extract(map, result.vertices, result.generalized, work);
}

mapping::Field field(const PgTriple& value, const PgTriple& direction, const Position& packed,
                     const Position& increment) {
    mapping::Field result{};
    for (unsigned i = 0; i < 3; ++i) {
        result.value[i] = exact(packed[i]);
        result.direction += abs(direction[i]);
        result.gap += abs(value[i] - result.value[i]);
        result.direction_gap += abs(direction[i] - exact(increment[i]));
    }
    return result;
}
void measure(mapping::MeasuredWing& fields, const MovingWing& motion, const grid::Mesh& mesh,
             transfer::Motion state, transfer::Motion direction, grid::Work& work) {
    const auto points = motion.value.contact->topology().input().points;
    fields.points.reserve(points.size());
    fields.stations.reserve(motion.stations.size());
    for (std::size_t i = 0; i < mesh.sites.size(); ++i) {
        work.tick();
        const auto& site = mesh.sites[i];
        const auto base = grid::sample(mesh, i, state.q, state.v, work);
        const auto delta = grid::sample(mesh, i, direction.q, direction.v, work);
        if (site.kind == transfer::Kind::Vertex) {
            const auto n = fields.points.size();
            if (site.id != n || n >= points.size() || points[n].id.value != site.id ||
                motion.bound.at(n).point != points[n].id)
                throw Failure(Code::StaleGeneration, "j1.fields.point");
            fields.points.push_back(
                field(base.position, delta.position, points[n].current, motion.bound[n].location));
            auto& v = fields.surface_velocity.at(n);
            for (unsigned k = 0; k < 3; ++k)
                v.gap += abs(base.speed[k] - v.value[k]);
        } else {
            const auto n = fields.stations.size();
            const auto& a = motion.value.stations.at(n);
            const auto& b = motion.stations.at(n);
            if (site.id != n || a.face.value != site.id || b.face != a.face)
                throw Failure(Code::StaleGeneration, "j1.fields.station");
            fields.stations.push_back(
                {field(base.position, delta.position, a.location, b.location),
                 field(base.speed, delta.speed, a.surface_velocity, b.surface_velocity),
                 field(base.chord, delta.chord, a.chord_tangent, b.chord_tangent),
                 field(base.lateral, delta.lateral, a.span_tangent, b.span_tangent)});
        }
    }
}
numeric::Result<MovingWing> assemble_wing(mapping::MeasuredWing* fields, const PgGlobalPatch& patch,
                                          PlateGrid plan, transfer::Motion state,
                                          transfer::Motion direction, const MappingLimits& limits,
                                          const std::stop_token& stop) noexcept try {
    grid::Work work{limits.actions, stop};
    work.tick();
    if (plan.key != state.key || direction.key != plan.key || state.unit != direction.unit)
        throw Failure(Code::StaleGeneration, "j1.motion.key");
    const auto n = patch.transform.basis().basis.size();
    if (!n || state.q.size() != n || state.v.size() != n || direction.q.size() != n ||
        direction.v.size() != n)
        throw Failure(Code::InvalidInput, "j1.motion.columns");
    if (limits.conversion.metres < 0 || limits.conversion.tangent < 0 ||
        limits.conversion.speed < 0 || limits.conversion.coefficient < 0)
        throw Failure(Code::InvalidInput, "j1.motion.limits");
    if (patch.partition.data().mesh.layers.size() != 1)
        throw Failure(Code::Unsupported, "j1.motion.layers");
    const auto& graph = patch.transform.basis().graph;
    if (graph.sweep != 0)
        throw Failure(Code::Unsupported, "j1.motion.sweep");
    for (const auto& [power, value] : graph.height) {
        work.tick();
        if ((power.first || power.second) && value != 0)
            throw Failure(Code::Unsupported, "j1.motion.curved");
    }
    auto mesh = grid::build(patch, plan, 0, limits, work);
    grid::Variations delta{direction.q, {}, {}, {}};
    grid::propagate(delta, mesh, limits.conversion, work, direction.v);
    MovingWing out{};
    out.direction_error = delta.error;
    out.stations = std::move(delta.stations);
    for (const auto& p : delta.points) {
        work.tick();
        out.bound.push_back({p.point, p.location, {}});
    }
    for (const auto& v : direction.v)
        for (const auto& x : v) {
            work.tick();
            out.dofs.push_back({{out.dofs.size()},
                                grid::pack(x, out.direction_error.speed, limits.conversion.speed)});
        }
    // Reserve one row and at most n nonzeros per Cartesian component
    // for the independent velocity replay. The preparation has its own
    // by-value counter and cannot reuse those actions.
    if (delta.vertex_speed.size() > work.remaining / 3 / (n + 1))
        throw Failure(Code::ResourceExceeded, "j1.motion.replay");
    auto reserve = 3 * delta.vertex_speed.size() * (n + 1);
    if (fields) {
        const auto count = delta.vertex_speed.size();
        if (count > limits.bytes / (2 * sizeof(mapping::Field)) ||
            out.stations.size() >
                (limits.bytes - count * 2 * sizeof(mapping::Field)) / sizeof(mapping::Station))
            throw Failure(Code::ResourceExceeded, "j1.fields.bytes");
        if (count > (work.remaining - reserve) / 3 / n)
            throw Failure(Code::ResourceExceeded, "j1.fields.velocity");
        reserve += 3 * count * n;
        if (mesh.sites.size() > (work.remaining - reserve) / (2 * n + 1))
            throw Failure(Code::ResourceExceeded, "j1.fields.samples");
        reserve += mesh.sites.size() * (2 * n + 1);
        fields->surface_velocity.resize(count);
    }
    out.value =
        take(transfer::prepare({plan.key, mesh.rows, mesh.sites}, state, mesh.input(),
                               limits.conversion, limits.contact, work.remaining - reserve, stop));
    grid::Work replay{reserve, stop};
    nodal_speed(out, delta.vertex_speed, limits.conversion.speed, replay, fields);
    if (fields)
        measure(*fields, out, mesh, state, direction, replay);
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.motion.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.motion.arithmetic"));
}
} // namespace
numeric::Result<MovingWing> moving_wing(const PgGlobalPatch& patch, PlateGrid plan,
                                        transfer::Motion state, transfer::Motion direction,
                                        const MappingLimits& limits,
                                        const std::stop_token& stop) noexcept {
    return assemble_wing(nullptr, patch, plan, state, direction, limits, stop);
}
numeric::Result<mapping::MeasuredWing>
mapping::measured_wing(const PgGlobalPatch& patch, PlateGrid plan, transfer::Motion state,
                       transfer::Motion direction, const MappingLimits& limits,
                       const std::stop_token& stop) noexcept {
    MeasuredWing fields{};
    auto motion = assemble_wing(&fields, patch, plan, state, direction, limits, stop);
    if (!motion)
        return std::unexpected(motion.error());
    fields.motion = std::move(*motion);
    return fields;
}
numeric::Result<PlateForces> plate_forces(const MovingWing& map,
                                          const aero::detail::UnsteadySolution& result,
                                          std::uint64_t actions,
                                          const std::stop_token& stop) noexcept try {
    grid::Work work{actions, stop};
    return forces(map, result, work);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.motion.force_storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.motion.force_arithmetic"));
}
numeric::Result<MovingForces> plate_forces(const MovingWing& map,
                                           const aero::detail::UnsteadyTangent& result,
                                           std::uint64_t actions,
                                           const std::stop_token& stop) noexcept try {
    grid::Work work{actions, stop};
    return MovingForces{map.value.key, forces(map, result.value, work),
                        extract(map, result.vertices, result.generalized, work)};
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.motion.force_storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.motion.force_arithmetic"));
}
} // namespace uvlas::coupled::j1
