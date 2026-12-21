#include "aero/query.hpp"

#include "aero/p1_interval.hpp"

#include <algorithm>
#include <cmath>
namespace uvlas::aero::detail::p1 {
namespace {
using numeric::Code;
template <class T, class Key>
std::size_t lookup(std::span<const T> rows, Key key, std::stop_token stop) {
    for (std::size_t i = 0; i < rows.size(); ++i) {
        check(stop);
        if (rows[i].id == key)
            return i;
    }
    throw Code::InvalidInput;
}
Integer checked(numeric::WordPair v) {
    if (!std::isfinite(v.hi) || !std::isfinite(v.lo))
        throw Code::Nonfinite;
    return exact(v);
}
Raw coordinates(const Position& p) {
    return {checked(p[0]), checked(p[1]), checked(p[2])};
}
// Input words are multiples of 2^-1074. The scale conversion below
// divides only coefficients on that grid; it loses no bits.
const Integer unit = Integer(1) << 1074;
Integer weight(numeric::WordPair value) {
    const Integer raw = checked(value) / unit;
    if (raw < 0 || raw > unit)
        throw Code::InvalidInput;
    return raw;
}
struct Resolver {
    const Topology& topology;
    std::stop_token stop;
    MaterialMap& map;
    const Facet& facet(FacetId id) const {
        auto facets = topology.facets();
        auto it = std::ranges::lower_bound(facets, id, {}, &Facet::id);
        if (it == facets.end() || it->id != id)
            throw Code::InvalidInput;
        return *it;
    }
    Raw vertex(PointId id) const {
        auto points = topology.input().points;
        return coordinates(points[lookup(points, id, stop)].current);
    }
    Raw operator()(const FreePoint& p, Support&) const {
        return coordinates(p.coordinates);
    }
    Raw operator()(SourceVertex p, Support& support) const {
        const auto canonical = topology.point_owners()[lookup(topology.input().points, p.id, stop)];
        support = canonical;
        map.terms[map.count++] = {canonical, unit};
        return vertex(canonical);
    }
    Raw operator()(SourceEdge p, Support& support) const {
        const auto& edge = topology.edge_owners()[lookup(topology.input().edges, p.id, stop)];
        const auto t = weight(p.t);
        if (t == 0)
            support = edge.first;
        else if (t == unit)
            support = edge.last;
        else
            support = edge.id;
        if (t < unit)
            map.terms[map.count++] = {edge.first, unit - t};
        if (t > 0)
            map.terms[map.count++] = {edge.last, t};
        const auto a = vertex(edge.first), b = vertex(edge.last);
        Raw point;
        for (std::size_t j = 0; j < 3; ++j)
            point[j] = ((unit - t) * a[j] + t * b[j]) / unit;
        return point;
    }
    Raw operator()(SourceFace p, Support& support) const {
        const auto& f = facet(p.id);
        const auto u = weight(p.u), v = weight(p.v);
        if (u + v > unit)
            throw Code::InvalidInput;
        const std::array<Integer, 3> weights{unit - u - v, u, v};
        Raw point{};
        support = f.id;
        for (std::size_t i = 0; i < 3; ++i) {
            if (weights[i] == 0)
                continue;
            map.terms[map.count++] = {f.vertices[i], weights[i]};
            const auto a = vertex(f.vertices[i]);
            if (weights[i] == unit)
                support = f.vertices[i];
            else if (weights[(i + 2) % 3] == 0)
                support = f.geometry[i].id;
            for (std::size_t j = 0; j < 3; ++j)
                point[j] += weights[i] * (a[j] / unit);
        }
        return point;
    }
};
bool member(const Facet& f, const Support& support) {
    if (auto point = std::get_if<PointId>(&support))
        return std::ranges::find(f.vertices, *point) != f.vertices.end();
    if (auto edge = std::get_if<EdgeId>(&support))
        return std::ranges::find(f.geometry, *edge, &DirectedEdge::id) != f.geometry.end();
    if (auto face = std::get_if<FacetId>(&support))
        return *face == f.id;
    return false;
}
} // namespace
Resolved resolve(const P1Query& input, std::stop_token stop) {
    if (!input.snapshot)
        throw Code::InvalidInput;
    Resolved result;
    Resolver resolver{input.snapshot->topology(), stop, result.map};
    const auto& f = resolver.facet(input.target);
    result.radius = checked(input.radius);
    if (result.radius < 0)
        throw Code::InvalidInput;
    for (std::size_t i = 0; i < 3; ++i)
        result.vertices[i] = resolver.vertex(f.vertices[i]);
    result.point = std::visit([&](const auto& source) { return resolver(source, result.support); },
                              input.source);
    result.belongs = member(f, result.support);
    return result;
}
} // namespace uvlas::aero::detail::p1
