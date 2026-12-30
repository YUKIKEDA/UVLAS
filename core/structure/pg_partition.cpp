#include "numeric/owned_array.hpp"
#include "structure/pg_partition_detail.hpp"

#include <algorithm>
#include <map>
#include <new>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>

namespace uvlas::structure {
namespace {
using namespace partition_detail;
using Pair = std::pair<std::size_t, std::size_t>;
void verify_name(std::string_view name, Work& work) {
    unsigned lower = 0x80, upper = 0xbf, more = 0;
    for (const char c : name) {
        work.visit();
        const auto b = static_cast<unsigned char>(c);
        if (more != 0) {
            if (b < lower || b > upper)
                throw Code::InvalidInput;
            --more;
            lower = 0x80;
            upper = 0xbf;
        } else if (b >= 0x80) {
            if (b < 0xc2 || b > 0xf4)
                throw Code::InvalidInput;
            more = b < 0xe0 ? 1U : (b < 0xf0 ? 2U : 3U);
            if (b == 0xe0)
                lower = 0xa0;
            if (b == 0xed)
                upper = 0x9f;
            if (b == 0xf0)
                lower = 0x90;
            if (b == 0xf4)
                upper = 0x8f;
        }
    }
    if (more != 0)
        throw Code::InvalidInput;
}
void validate(const PgRankData& rank, const PgMesh& m, Work& work) {
    if (rank.domain.empty() || rank.basis.empty() || m.nodes.size() != m.thickness.size() ||
        m.triangles.empty() || m.layers.empty())
        throw Code::InvalidInput;
    work.check(rank.graph.x0);
    work.check(rank.graph.width);
    work.check(rank.graph.sweep);
    for (const auto& term : rank.graph.height)
        work.check(term.second);
    for (const auto& p : rank.domain)
        work.check(p);
    work.record(rank.domain.size());
    work.record(m.nodes.size());
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
        work.check(m.nodes[i]);
        work.check(m.thickness[i]);
        if (m.thickness[i] <= 0)
            throw Code::InvalidInput;
    }
    work.record(m.triangles.size());
    for (const auto& [i, j, k] : m.triangles) {
        work.visit();
        if (i >= m.nodes.size() || j >= m.nodes.size() || k >= m.nodes.size() || i == j || j == k ||
            i == k)
            throw Code::InvalidInput;
        if (cross(m.nodes[i], m.nodes[j], m.nodes[k]) == 0)
            throw Code::GeometryInvalid;
    }
    work.record(m.layers.size());
    Q z = -1;
    std::set<std::uint64_t> layers;
    for (const auto& l : m.layers) {
        work.check(l.lower);
        work.check(l.upper);
        if (l.lower != z || l.upper <= l.lower || !layers.insert(l.id).second)
            throw Code::InvalidInput;
        z = l.upper;
    }
    if (z != 1)
        throw Code::InvalidInput;
    std::uint64_t bytes = 0;
    work.record(m.boundaries.size());
    for (const auto& x : m.boundaries) {
        work.check(x.start);
        work.check(x.end);
        if (x.name.empty() || x.start == x.end)
            throw Code::InvalidInput;
        if (x.name.size() > work.limits.text_bytes - bytes)
            throw Code::ResourceExceeded;
        bytes += x.name.size();
        verify_name(x.name, work);
    }
    work.record(m.cuts.size());
    for (const auto& x : m.cuts) {
        work.check(x.start);
        work.check(x.end);
        if (x.start == x.end)
            throw Code::InvalidInput;
    }
}
Q height(const PgPartitionData& d, std::size_t piece, const Point& p, Work& work) {
    const auto& mesh = d.mesh;
    const auto& idx = mesh.triangles[d.pieces[piece].material_triangle];
    const auto& v = mesh.nodes;
    Q total = 0;
    for (unsigned i = 0; i < 3; ++i)
        total += mesh.thickness[idx[i]] * cross(v[idx[(i + 1) % 3]], v[idx[(i + 2) % 3]], p);
    total /= cross(v[idx[0]], v[idx[1]], v[idx[2]]);
    work.check(total);
    if (total <= 0)
        throw Code::GeometryInvalid;
    return total;
}
void volumes(Work& work) {
    auto& d = work.out;
    for (std::size_t k = 0; k < d.pieces.size(); ++k) {
        const auto& p = d.pieces[k];
        Q total = 0;
        for (std::size_t i = 2; i < p.vertices.size(); ++i) {
            work.visit();
            const std::array ids{p.vertices[0], p.vertices[i - 1], p.vertices[i]};
            const std::array vertices{d.vertices[ids[0]], d.vertices[ids[1]], d.vertices[ids[2]]};
            const Q twice = cross(vertices[0], vertices[1], vertices[2]);
            if (twice < 0)
                throw Code::RankUnresolved;
            if (twice == 0)
                continue;
            work.check(twice);
            total += twice;
            work.record();
            d.triangles.push_back({k, ids, twice});
            PgTriple h;
            for (unsigned j = 0; j < 3; ++j)
                h[j] = height(d, k, vertices[j], work);
            for (const auto& l : d.mesh.layers) {
                work.record(3);
                const auto v = d.volumes.size();
                d.volumes.push_back({p.cell_s, p.cell_t, vertices, h, l.lower, l.upper, l.id, k});
                d.horizontal.push_back({v, false, l.lower == -1, l.lower});
                d.horizontal.push_back({v, true, l.upper == 1, l.upper});
            }
        }
        if (total != 2 * p.area)
            throw Code::RankUnresolved;
    }
}
void gather(Work& work) {
    auto& d = work.out;
    std::map<Pair, PgAtomicEdge> edges;
    for (std::size_t k = 0; k < d.pieces.size(); ++k) {
        const auto& ids = d.pieces[k].vertices;
        auto prev = ids.back();
        for (const auto v : ids) {
            work.visit();
            const Pair key = std::minmax(prev, v);
            auto [it, fresh] = edges.try_emplace(key);
            auto& e = it->second;
            if (fresh) {
                work.record();
                e.first = key.first;
                e.second = key.second;
            }
            auto& slot = prev < v ? e.left : e.right;
            if (slot)
                throw Code::RankUnresolved;
            slot = k;
            prev = v;
        }
    }
    d.edges.reserve(edges.size());
    for (auto& e : edges)
        d.edges.push_back(std::move(e.second));
}
Q length(const Point& a, const Point& b) {
    return abs(a.s - b.s) + abs(a.t - b.t);
}
bool forward(const Point& a, const Point& b) {
    return a.s < b.s || (a.s == b.s && a.t < b.t);
}
// A collinear fan may span several consecutive atomic edges. Use
// barycentric endpoints in its positive triangle, never a zero-area fan.
struct Trace {
    std::size_t first_volume{};
    Point u, v;
};
Trace trace(std::size_t piece, const Point& start, const Point& end, Work& work) {
    const auto& d = work.out;
    for (const auto& tri :
         std::ranges::equal_range(d.triangles, piece, {}, &PgIntegrationTriangle::piece)) {
        work.visit();
        const auto& ids = tri.vertices;
        const auto& a = d.vertices[ids[0]];
        const auto& b = d.vertices[ids[1]];
        const auto& c = d.vertices[ids[2]];
        const auto weights = [&](const Point& p) {
            return Point{cross(c, a, p) / tri.twice_area, cross(a, b, p) / tri.twice_area};
        };
        const auto inside = [](const Point& p) { return p.s >= 0 && p.t >= 0 && p.s + p.t <= 1; };
        const auto u = weights(start), v = weights(end);
        if (inside(u) && inside(v)) {
            work.check(u);
            work.check(v);
            const auto index = static_cast<std::size_t>(&tri - d.triangles.data());
            return {index * d.mesh.layers.size(), u, v};
        }
    }
    throw Code::RankUnresolved;
}
void perimeter(std::size_t index, numeric::Array<Q>& domain, numeric::Array<Q>& named, Work& work) {
    auto& d = work.out;
    auto& e = d.edges[index];
    const auto& a = d.vertices[e.first];
    const auto& b = d.vertices[e.second];
    const Q span = length(a, b);
    for (std::size_t i = 0; i < d.domain.size(); ++i) {
        work.visit();
        const auto& u = d.domain[i];
        const auto& v = d.domain[(i + 1) % d.domain.size()];
        if (!between(u, v, a) || !between(u, v, b))
            continue;
        if (e.domain || (forward(u, v) != d.clockwise) != e.left.has_value())
            throw Code::RankUnresolved;
        e.domain = PgSegmentOrigin{i, forward(u, v)};
        domain[i] += span;
    }
    if (!e.domain)
        throw Code::RankUnresolved;
    std::set<std::string_view> names;
    for (std::size_t i = 0; i < named.size(); ++i) {
        work.visit();
        const auto& seg = d.mesh.boundaries[i];
        if (!between(seg.start, seg.end, a) || !between(seg.start, seg.end, b))
            continue;
        if (!names.insert(seg.name).second)
            throw Code::GeometryInvalid;
        work.record();
        e.named.push_back({i, forward(seg.start, seg.end)});
        named[i] += span;
    }
    if (!e.left && !e.right)
        throw Code::RankUnresolved;
    const auto piece = e.left.value_or(e.right.value_or(0));
    const auto& start = e.left ? a : b;
    const auto& end = e.left ? b : a;
    const Point delta{end.s - start.s, end.t - start.t};
    work.check(delta);
    const auto ref = trace(piece, start, end, work);
    const Q h0 = height(d, piece, start, work), h1 = height(d, piece, end, work);
    for (std::size_t l = 0; l < d.mesh.layers.size(); ++l) {
        work.record();
        d.lateral.push_back({index, piece, l, delta, h0, h1, ref.first_volume + l, ref.u, ref.v});
    }
}
std::size_t root(numeric::Array<std::size_t>& parent, std::size_t i) {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}
void connect(Work& work) {
    auto& d = work.out;
    gather(work);
    numeric::Array<std::size_t> parent(d.pieces.size());
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    numeric::Array<Q> domain(d.domain.size()), named(d.mesh.boundaries.size());
    for (std::size_t i = 0; i < d.edges.size(); ++i) {
        const auto& e = d.edges[i];
        if (!e.left || !e.right) {
            perimeter(i, domain, named, work);
            continue;
        }
        const auto& a = d.pieces[*e.left];
        const auto& b = d.pieces[*e.right];
        work.visit();
        if (a.material_triangle != b.material_triangle)
            for (const auto v : {e.first, e.second})
                if (height(d, *e.left, d.vertices[v], work) !=
                    height(d, *e.right, d.vertices[v], work))
                    throw Code::GeometryInvalid;
        if (a.cell_s == b.cell_s && a.cell_t == b.cell_t) {
            const auto l = root(parent, *e.left), r = root(parent, *e.right);
            parent[std::max(l, r)] = std::min(l, r);
        }
    }
    for (std::size_t i = 0; i < domain.size(); ++i)
        if (domain[i] != length(d.domain[i], d.domain[(i + 1) % domain.size()]))
            throw Code::RankUnresolved;
    for (std::size_t i = 0; i < named.size(); ++i) {
        const auto& x = d.mesh.boundaries[i];
        if (named[i] != length(x.start, x.end))
            throw Code::GeometryInvalid;
    }
    for (std::size_t i = 0; i < d.pieces.size(); ++i) {
        work.visit();
        auto& p = d.pieces[i];
        const auto component = root(parent, i);
        auto& cell = d.cells[p.cell_s * 2 * d.graph.n + p.cell_t];
        p.component = component == i ? cell.components++ : d.pieces[component].component;
    }
}
// Exact closed intersection with each cell. Contacts never contribute
// area or join components that only touch at a point.
bool clip(const Q& a, const Q& b, unsigned axis, unsigned side, Q& lo, Q& hi) {
    if (a == b)
        return axis <= a * side && a * side <= axis + 1;
    const Q p = (Q(axis, side) - a) / (b - a), q = (Q(axis + 1, side) - a) / (b - a);
    lo = std::max(lo, std::min(p, q));
    hi = std::min(hi, std::max(p, q));
    return lo <= hi;
}
void contacts(const PgRankData& rank, Work& work) {
    auto& d = work.out;
    const auto side = 2 * d.graph.n;
    for (unsigned s = 0; s < side; ++s)
        for (unsigned t = 0; t < side; ++t) {
            auto& cell = d.cells[s * side + t];
            work.check(cell.area);
            if (cell.area != rank.area.at(s * side + t))
                throw Code::StaleGeneration;
            for (std::size_t k = 0; k < d.domain.size(); ++k) {
                work.visit();
                const auto& a = d.domain[k];
                const auto& b = d.domain[(k + 1) % d.domain.size()];
                Q lo = 0, hi = 1;
                if (!clip(a.s, b.s, s, side, lo, hi) || !clip(a.t, b.t, t, side, lo, hi))
                    continue;
                const auto at = [&](const Q& x) {
                    return Point{a.s + x * (b.s - a.s), a.t + x * (b.t - a.t)};
                };
                work.record();
                cell.contacts.push_back({k, at(lo), at(hi)});
                work.check(cell.contacts.back().start);
                work.check(cell.contacts.back().end);
            }
        }
}
} // namespace
numeric::Result<PgPartition> PgPartition::make(const PgRank& rank, const PgMesh& mesh,
                                               PgPartitionLimits limits,
                                               const std::stop_token& stop) noexcept try {
    PgPartition result;
    auto& d = result.data_;
    partition_detail::Work work{limits, stop, d};
    work.visit();
    const auto& b = rank.data();
    validate(b, mesh, work);
    d.mesh = mesh;
    d.graph = b.graph;
    d.domain = b.domain;
    Rational twice = 0;
    for (std::size_t i = 0; i < d.domain.size(); ++i) {
        work.visit();
        const auto& a = d.domain[i];
        const auto& c = d.domain[(i + 1) % d.domain.size()];
        twice += a.s * c.t - a.t * c.s;
    }
    d.clockwise = twice < 0;
    arrange(work);
    contacts(b, work);
    volumes(work);
    connect(work);
    identity(work);
    work.visit();
    return result;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "pg.partition"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "pg.partition"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "pg.partition"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::RankUnresolved, "pg.partition"));
}
} // namespace uvlas::structure
