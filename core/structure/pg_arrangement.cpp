#include "numeric/owned_array.hpp"
#include "structure/pg_partition_detail.hpp"

#include <algorithm>
#include <map>
#include <utility>

namespace uvlas::structure::partition_detail {
namespace {
using Line = std::array<Z, 3>;
using Sources = std::map<Line, numeric::Array<PgLineOrigin>>;
using Pair = std::pair<std::size_t, std::size_t>;
Line homogeneous(const Point& p) {
    return {numerator(p.s) * denominator(p.t), numerator(p.t) * denominator(p.s),
            denominator(p.s) * denominator(p.t)};
}
Line join(const Line& p, const Line& q) {
    return {p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]};
}
Line support(const Point& p, const Point& q) {
    auto l = join(homogeneous(p), homogeneous(q));
    Z d = gcd(gcd(l[0], l[1]), l[2]);
    if (d == 0)
        throw Code::InvalidInput;
    if (l[0] < 0 || (l[0] == 0 && l[1] < 0))
        d = -d;
    for (auto& v : l)
        v /= d;
    return l;
}
void lines(Work& work) {
    auto& d = work.out;
    const auto& mesh = d.mesh;
    Sources table;
    const auto add = [&](const Point& p, const Point& q, PgLineKind kind, std::size_t index) {
        work.record();
        const auto line = support(p, q);
        for (const auto& x : line)
            if (x != 0 && boost::multiprecision::msb(abs(x)) >= work.limits.integer_bits)
                throw Code::ResourceExceeded;
        auto& sources = table[line];
        if (table.size() > work.limits.lines)
            throw Code::ResourceExceeded;
        sources.push_back({kind, index});
    };
    std::size_t endpoint = 0;
    const auto split = [&](const Point& p) {
        add({p.s, 0}, {p.s, 1}, PgLineKind::VertexS, endpoint);
        add({0, p.t}, {1, p.t}, PgLineKind::VertexT, endpoint);
        ++endpoint;
    };
    for (std::size_t i = 0; i < d.domain.size(); ++i) {
        add(d.domain[i], d.domain[(i + 1) % d.domain.size()], PgLineKind::Domain, i);
        split(d.domain[i]);
    }
    for (const auto& p : mesh.nodes)
        split(p);
    std::size_t edge = 0;
    for (const auto& tri : mesh.triangles)
        for (unsigned j = 0; j < 3; ++j)
            add(mesh.nodes[tri[j]], mesh.nodes[tri[(j + 1) % 3]], PgLineKind::Mesh, edge++);
    const auto segments = [&](const auto& items, PgLineKind kind) {
        std::size_t i = 0;
        for (const auto& x : items) {
            add(x.start, x.end, kind, i++);
            split(x.start);
            split(x.end);
        }
    };
    segments(mesh.boundaries, PgLineKind::Named);
    segments(mesh.cuts, PgLineKind::Cut);
    const auto side = 2 * d.graph.n;
    for (unsigned i = 0; i <= side; ++i) {
        const Q x(i, side);
        add({x, 0}, {x, 1}, PgLineKind::CellS, i);
        add({0, x}, {1, x}, PgLineKind::CellT, i);
    }
    for (auto& [l, s] : table)
        d.lines.push_back({l, std::move(s)});
}
struct Arrangement {
    std::map<Pair, std::size_t> intersection;
    numeric::Array<numeric::Array<std::size_t>> incident;
    std::array<std::size_t, 4> square{};
};
Arrangement intersect(Work& work) {
    auto& d = work.out;
    using Key = std::pair<Q, Q>;
    std::map<Key, numeric::Array<Pair>> points;
    const auto n = d.lines.size();
    for (std::size_t i = 0; i < n; ++i)
        for (auto j = i + 1; j < n; ++j) {
            work.visit();
            auto x = join(d.lines[i].coefficients, d.lines[j].coefficients);
            if (x[2] == 0)
                continue;
            if (x[2] < 0)
                for (auto& v : x)
                    v = -v;
            if (x[0] < 0 || x[1] < 0 || x[0] > x[2] || x[1] > x[2])
                continue;
            work.record();
            points[{Q(x[0], x[2]), Q(x[1], x[2])}].emplace_back(i, j);
            if (points.size() > work.limits.vertices)
                throw Code::ResourceExceeded;
        }
    Arrangement a;
    a.incident.resize(n);
    for (const auto& [key, pairs] : points) {
        const auto v = d.vertices.size();
        work.record();
        d.vertices.push_back({key.first, key.second});
        work.check(d.vertices.back());
        for (const auto& pair : pairs) {
            const auto [i, j] = pair;
            a.intersection.emplace(pair, v);
            d.intersections.push_back({i, j, v});
            for (const auto line : {i, j}) {
                auto& list = a.incident[line];
                if (list.empty() || list.back() != v)
                    list.push_back(v);
            }
        }
    }
    const std::array<Point, 4> corners{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    for (unsigned i = 0; i < 4; ++i) {
        const auto key = support(corners[(i + 3) % 4], corners[i]);
        const auto found = std::ranges::lower_bound(d.lines, key, {}, &PgSupportLine::coefficients);
        if (found == d.lines.end() || found->coefficients != key)
            throw Code::RankUnresolved;
        a.square[i] = static_cast<std::size_t>(found - d.lines.begin());
    }
    return a;
}
struct Corner {
    std::size_t vertex, incoming;
};
using Ring = numeric::Array<Corner>;
numeric::Array<Ring> split(const Arrangement& a, Work& work) {
    const auto& d = work.out;
    Ring square;
    for (unsigned i = 0; i < 4; ++i) {
        const auto first = a.square[i], second = a.square[(i + 1) % 4];
        square.push_back({a.intersection.at(std::minmax(first, second)), first});
    }
    if (work.limits.pieces == 0)
        throw Code::ResourceExceeded;
    numeric::Array<Ring> pieces{square};
    numeric::Array<int> signs(d.vertices.size());
    for (std::size_t line = 0; line < d.lines.size(); ++line) {
        const auto& l = d.lines[line].coefficients;
        for (std::size_t i = 0; i < signs.size(); ++i) {
            work.visit();
            const auto& p = d.vertices[i];
            const Q value = l[0] * p.s + l[1] * p.t + l[2];
            signs[i] = value == 0 ? 0 : (value > 0 ? 1 : -1);
        }
        numeric::Array<Ring> next;
        for (auto& ring : pieces) {
            bool plus = false, minus = false;
            for (const auto& corner : ring) {
                work.visit();
                plus = plus || signs[corner.vertex] > 0;
                minus = minus || signs[corner.vertex] < 0;
            }
            if (!plus || !minus) {
                next.push_back(std::move(ring));
                continue;
            }
            for (const int direction : {1, -1}) {
                Ring output;
                auto previous = signs[ring.back().vertex] * direction;
                for (const auto& corner : ring) {
                    work.visit();
                    const auto side = signs[corner.vertex] * direction;
                    if (side * previous < 0) {
                        const auto cross_id = a.intersection.at(std::minmax(line, corner.incoming));
                        output.push_back({cross_id, side > 0 ? line : corner.incoming});
                    }
                    if (side >= 0)
                        output.push_back(
                            {corner.vertex, side == 0 && previous < 0 ? line : corner.incoming});
                    previous = side;
                }
                if (output.size() < 3)
                    throw Code::RankUnresolved;
                next.push_back(std::move(output));
            }
            if (next.size() > work.limits.pieces)
                throw Code::ResourceExceeded;
        }
        if (next.size() > work.limits.pieces)
            throw Code::ResourceExceeded;
        pieces = std::move(next);
    }
    return pieces;
}
// On a fixed support line lexicographic vertex order is monotone.
// Restore every incidence even on edges touched only at a junction.
numeric::Array<std::size_t> atomize(const Ring& ring, const Arrangement& a, Work& work) {
    numeric::Array<std::size_t> vertices;
    auto from = ring.back().vertex;
    for (const auto& c : ring) {
        const auto& on = a.incident[c.incoming];
        auto it = std::ranges::lower_bound(on, from);
        const auto end = std::ranges::lower_bound(on, c.vertex);
        if (it == on.end() || end == on.end() || *it != from || *end != c.vertex || it == end)
            throw Code::RankUnresolved;
        while (it != end) {
            work.visit();
            vertices.push_back(*it);
            if (it < end)
                ++it;
            else
                --it;
        }
        from = c.vertex;
    }
    std::ranges::rotate(vertices, std::ranges::min_element(vertices));
    return vertices;
}
Point interior(const numeric::Array<std::size_t>& ring, Work& work) {
    const auto& points = work.out.vertices;
    for (std::size_t i = 2; i < ring.size(); ++i) {
        work.visit();
        const auto& a = points[ring[i - 2]];
        const auto& b = points[ring[i - 1]];
        const auto& c = points[ring[i]];
        if (cross(a, b, c) != 0)
            return {(a.s + b.s + c.s) / 3, (a.t + b.t + c.t) / 3};
    }
    throw Code::RankUnresolved;
}
bool inside(const Point& p, Work& work) {
    const auto& domain = work.out.domain;
    std::int64_t winding = 0;
    for (std::size_t i = 0; i < domain.size(); ++i) {
        work.visit();
        const auto& a = domain[i];
        const auto& b = domain[(i + 1) % domain.size()];
        const auto det = cross(a, b, p);
        if (det == 0 && between(a, b, p))
            throw Code::RankUnresolved;
        if (a.t <= p.t && b.t > p.t && det > 0)
            ++winding;
        if (b.t <= p.t && a.t > p.t && det < 0)
            --winding;
    }
    return winding != 0;
}
std::size_t material(const Point& p, Work& work) {
    const auto& mesh = work.out.mesh;
    std::optional<std::size_t> found;
    for (std::size_t i = 0; i < mesh.triangles.size(); ++i) {
        work.visit();
        const auto& ids = mesh.triangles[i];
        const auto& a = mesh.nodes[ids[0]];
        const auto& b = mesh.nodes[ids[1]];
        const auto& c = mesh.nodes[ids[2]];
        const Q x = cross(a, b, p), y = cross(b, c, p), z = cross(c, a, p);
        if (x == 0 || y == 0 || z == 0)
            throw Code::RankUnresolved;
        if ((x > 0) == (y > 0) && (x > 0) == (z > 0)) {
            if (found)
                throw Code::GeometryInvalid;
            found = i;
        }
    }
    if (!found)
        throw Code::GeometryInvalid;
    return *found;
}
unsigned cell(const Q& x, unsigned side) {
    for (unsigned i = 0; i < side; ++i)
        if (i < x * side && x * side < i + 1)
            return i;
    throw Code::RankUnresolved;
}
} // namespace
void arrange(Work& work) {
    lines(work);
    const auto a = intersect(work);
    auto& d = work.out;
    const auto side = 2 * d.graph.n;
    d.cells.resize(std::size_t{side} * side);
    for (const auto& ring : split(a, work)) {
        auto v = atomize(ring, a, work);
        const auto p = interior(v, work);
        if (!inside(p, work))
            continue;
        work.record(v.size() + 1);
        const auto s = cell(p.s, side), t = cell(p.t, side);
        Q twice = 0;
        for (std::size_t i = 0; i < v.size(); ++i) {
            work.visit();
            const auto& x = d.vertices[v[i]];
            const auto& y = d.vertices[v[(i + 1) % v.size()]];
            twice += x.s * y.t - x.t * y.s;
        }
        if (twice <= 0)
            throw Code::RankUnresolved;
        work.check(Q(twice / 2));
        d.cells[s * side + t].area += twice / 2;
        d.pieces.push_back({s, t, 0, material(p, work), std::move(v), twice / 2});
    }
}
} // namespace uvlas::structure::partition_detail
