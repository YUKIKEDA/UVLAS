#include "aero/topology.hpp"

#include "aero/exact.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::aero {
namespace {
using numeric::Code;
using numeric::Failure;
using numeric::Index;

template <std::size_t N, class IdType>
[[noreturn]] void fail(const char (&operation)[N], IdType id, Code code = Code::InvalidInput) {
    Failure f(code, operation);
    f.id = numeric::PhysicalId{id.value};
    throw f;
}

void poll(std::stop_token stop) {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "aero.topology");
}

template <class Key>
class Lookup {
public:
    template <class T>
    explicit Lookup(const std::vector<T>& input) {
        order_.reserve(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
            order_.emplace_back(input[i].id, i);
        std::sort(order_.begin(), order_.end());
        for (std::size_t i = 1; i < order_.size(); ++i)
            if (order_[i - 1].first == order_[i].first)
                fail("aero.duplicate_id", order_[i].first);
    }
    std::size_t operator()(Key id) const {
        const auto it =
            std::lower_bound(order_.begin(), order_.end(), std::pair{id, std::size_t{0}});
        if (it == order_.end() || it->first != id)
            fail("aero.unknown_id", id);
        return it->second;
    }

private:
    std::vector<std::pair<Key, std::size_t>> order_;
};

bool same(const Position& a, const Position& b) {
    for (std::size_t i = 0; i < 3; ++i)
        if (detail::exact(a[i]) != detail::exact(b[i]))
            return false;
    return true;
}

int sign(DirectedEdge edge) {
    if (edge.sign != 1 && edge.sign != -1)
        fail("aero.edge_sign", edge.id);
    return edge.sign;
}

DirectedEdge reverse(DirectedEdge edge) {
    return {edge.id, -sign(edge)};
}

struct Incidence {
    std::size_t bound_count{};
    FaceId face{};
    int bound_sign{};
    bool positive_wake{}, negative_wake{};
};

void check_size(TopologyInput data) {
    constexpr auto limit = static_cast<std::size_t>(std::numeric_limits<Index>::max());
    if (data.points.size() > limit / sizeof(Point) || data.edges.size() > limit / sizeof(Edge) ||
        data.faces.size() > limit / sizeof(Face) || data.faces.size() > limit / 2 / sizeof(Facet) ||
        data.trailing.size() > limit / sizeof(TrailingEdge))
        throw Failure(Code::ResourceExceeded, "aero.topology.size");
}
} // namespace

TopologyInput Topology::input() const& noexcept {
    return {raw_points_, raw_edges_, raw_faces_, raw_trailing_};
}

numeric::Result<Material> Topology::release(Index owner, ReleaseEpoch epoch) const noexcept {
    if (owner < 0 || static_cast<std::size_t>(owner) >= attached_.size())
        return std::unexpected(Failure(Code::InvalidInput, "aero.release.owner"));
    return Material{attached_[static_cast<std::size_t>(owner)].point, epoch};
}

numeric::Result<Topology::Owner> Topology::build(TopologyInput input, std::stop_token stop) noexcept
    try {
    poll(stop);
    check_size(input);
    auto output = std::shared_ptr<Topology>(new Topology);
    auto& t = *output;
    t.raw_points_.assign(input.points.begin(), input.points.end());
    t.raw_edges_.assign(input.edges.begin(), input.edges.end());
    t.raw_faces_.assign(input.faces.begin(), input.faces.end());
    t.raw_trailing_.assign(input.trailing.begin(), input.trailing.end());
    const Lookup<PointId> point(t.raw_points_);
    const Lookup<EdgeId> edge(t.raw_edges_);
    const Lookup<FaceId> face(t.raw_faces_);
    (void)face;
    for (const auto& p : t.raw_points_) {
        poll(stop);
        for (const auto* xyz : {&p.reference, &p.current})
            for (auto word : *xyz)
                if (!std::isfinite(word.hi) || !std::isfinite(word.lo))
                    fail("aero.coordinate", p.id, Code::Nonfinite);
    }
    t.points_.reserve(t.raw_points_.size());
    for (const auto& p : t.raw_points_) {
        poll(stop);
        if (p.alias_of) {
            const auto& owner = t.raw_points_[point(*p.alias_of)];
            if (owner.alias_of || p.map != owner.map || p.map_version != owner.map_version ||
                !same(p.reference, owner.reference) || !same(p.current, owner.current))
                fail("aero.point_alias", p.id);
        }
        t.points_.push_back(p.alias_of.value_or(p.id));
    }
    const auto resolve = [&](PointId id) { return t.points_[point(id)]; };
    t.edges_.reserve(t.raw_edges_.size());
    for (const auto& e : t.raw_edges_) {
        poll(stop);
        const auto a = resolve(e.from), b = resolve(e.to);
        const auto& x = t.raw_points_[point(a)];
        const auto& y = t.raw_points_[point(b)];
        if (a == b || same(x.reference, y.reference) || same(x.current, y.current))
            fail("aero.collapsed_edge", e.id, Code::GeometryInvalid);
        if (e.alias_of) {
            const auto& owner = t.raw_edges_[edge(*e.alias_of)];
            const auto u = resolve(owner.from), v = resolve(owner.to);
            if (owner.alias_of || std::minmax(u, v) != std::minmax(a, b))
                fail("aero.edge_alias", e.id);
        }
        t.edges_.push_back(
            {e.alias_of.value_or(e.id), std::min(a, b), std::max(a, b), a < b ? 1 : -1});
    }
    std::vector<Incidence> incidence(t.edges_.size());
    const auto add = [&](const Face& f, Child child, const Triangle& tri) {
        Facet facet{tri.id, f.id, f.role, child, {}, {}, {}};
        for (std::size_t i = 0; i < 3; ++i)
            facet.vertices[i] = resolve(tri.vertices[i]);
        std::array<int, 3> boundary{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto use = tri.boundary[i];
            const auto& e = t.edges_[edge(use.id)];
            const auto a = facet.vertices[i], b = facet.vertices[(i + 1) % 3];
            const int g = sign(use) * e.local_sign;
            if ((g > 0 ? e.first : e.last) != a || (g > 0 ? e.last : e.first) != b)
                fail("aero.facet_incidence", tri.id);
            facet.geometry[i] = {e.id, g};
            facet.induction[i] = {e.id, -g};
            for (std::size_t k = 0; k < 3; ++k) {
                if (facet.vertices[k] == e.first)
                    boundary[k] -= g;
                if (facet.vertices[k] == e.last)
                    boundary[k] += g;
            }
            auto& count = incidence[edge(e.id)];
            if (std::holds_alternative<Bound>(f.role)) {
                ++count.bound_count;
                count.face = f.id;
                count.bound_sign = -g;
            } else if (g < 0)
                count.positive_wake = true;
            else
                count.negative_wake = true;
        }
        // D2^I is the negative of D2^G, so this checks both integer products.
        if (boundary != std::array<int, 3>{})
            fail("aero.open_boundary", tri.id);
        t.facets_.push_back(facet);
    };
    for (const auto& f : t.raw_faces_) {
        poll(stop);
        if (const auto* tri = std::get_if<Triangle>(&f.shape))
            add(f, Child::Single, *tri);
        else {
            const auto& q = std::get<Quad>(f.shape);
            const auto& p = q.vertices;
            const auto& e = q.boundary;
            if (resolve(p[1]) == resolve(p[3]))
                fail("aero.collapsed_quad", f.id, Code::GeometryInvalid);
            add(f, Child::First,
                {q.children[0], {p[0], p[2], p[1]}, {q.diagonal, reverse(e[1]), reverse(e[0])}});
            add(f, Child::Second,
                {q.children[1],
                 {p[0], p[3], p[2]},
                 {reverse(e[3]), reverse(e[2]), reverse(q.diagonal)}});
        }
    }
    std::ranges::sort(t.facets_, {}, &Facet::id);
    for (std::size_t i = 1; i < t.facets_.size(); ++i)
        if (t.facets_[i - 1].id == t.facets_[i].id)
            fail("aero.duplicate_facet", t.facets_[i].id);

    // The transfer is a signed reference, never an average across bands.
    std::vector<DirectedEdge> sorted = t.raw_trailing_;
    std::ranges::sort(sorted, {}, &DirectedEdge::id);
    t.trailing_.reserve(sorted.size());
    for (auto te : sorted) {
        poll(stop);
        const auto index = edge(te.id);
        const auto& e = t.edges_[index];
        const auto& c = incidence[index];
        const int s = sign(te);
        if (te.id != e.id || c.bound_count != 1 || (s > 0 ? c.negative_wake : c.positive_wake) ||
            (!t.trailing_.empty() && t.trailing_.back().wake_source.id == te.id))
            fail("aero.trailing_edge", te.id);
        t.trailing_.push_back({te, c.face, -s * c.bound_sign, {}});
        t.attached_.push_back({e.first});
        t.attached_.push_back({e.last});
    }
    std::ranges::sort(t.attached_);
    t.attached_.erase(std::unique(t.attached_.begin(), t.attached_.end()), t.attached_.end());
    const auto ordinal = [&](PointId id) {
        return static_cast<Index>(
            std::lower_bound(t.attached_.begin(), t.attached_.end(), Attached{id}) -
            t.attached_.begin());
    };
    for (auto& te : t.trailing_) {
        poll(stop);
        const auto& e = t.edges_[edge(te.wake_source.id)];
        te.owners = {ordinal(e.first), ordinal(e.last)};
        if (te.wake_source.sign < 0)
            std::swap(te.owners[0], te.owners[1]);
    }
    poll(stop);
    return Owner(std::move(output));
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "aero.topology.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "aero.topology.size"));
} catch (const std::overflow_error&) {
    return std::unexpected(Failure(Code::PrecisionUnsupported, "aero.topology.exact"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "aero.topology"));
}
} // namespace uvlas::aero
