#include "aero/contact.hpp"

#include "aero/exact.hpp"
#include "aero/facet_intersection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::aero {
namespace {
using detail::exact;
using numeric::Code;
using numeric::Failure;
using Ord = std::size_t;
using Triple = std::array<Ord, 3>;
using Count = std::uint64_t;
struct Box {
    Triple low, high; // point ordinals, independently selected on each axis
};
struct Node {
    Box box;
    Ord leaves, left, right; // left is the facet ordinal for a leaf
};

void poll(std::stop_token stop) {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "aero.contact");
}

void reserve_visits(Ord facets, ContactLimits limits) {
    if (facets < 2)
        return;
    if (facets > std::numeric_limits<Ord>::max() / 2 / sizeof(Node))
        throw Failure(Code::ResourceExceeded, "aero.contact.nodes");
    const Count nodes = 2 * facets - 1;
    // Two complete passes in both configurations. A pass visits at most
    // N*(N+1)/2 unordered pairs, including self pairs. Do not refund work.
    if (nodes > limits.node_pairs / 2 / (nodes + 1))
        throw Failure(Code::ResourceExceeded, "aero.contact.node_pairs");
}

class Tree {
public:
    Tree(const Topology& topology, std::stop_token stop)
        : points_(topology.input().points), facets_(topology.facets()), stop_(stop) {
        std::vector<std::pair<PointId, Ord>> lookup;
        for (Ord i = 0; i < points_.size(); ++i) {
            poll(stop_);
            if (!points_[i].alias_of)
                lookup.emplace_back(points_[i].id, i);
        }
        std::ranges::sort(lookup);
        vertices_.reserve(facets_.size());
        for (const auto& f : facets_) {
            poll(stop_);
            Triple indices{};
            for (Ord k = 0; k < 3; ++k) {
                const auto key = std::pair{f.vertices[k], Ord{0}};
                const auto it = std::lower_bound(lookup.begin(), lookup.end(), key);
                if (it == lookup.end() || it->first != f.vertices[k])
                    throw Failure(Code::InvalidInput, "aero.contact.point");
                indices[k] = it->second;
            }
            vertices_.push_back(indices);
        }
    }

    ContactCounts check(Configuration configuration, Count& budget) {
        configuration_ = configuration;
        for (Ord i = 0; i < facets_.size(); ++i) {
            poll(stop_);
            if (detail::degenerate(corners(i))) {
                ContactFailure failure{Failure(Code::GeometryInvalid, "aero.contact.degenerate"),
                                       configuration, facets_[i].id};
                failure.failure.id = numeric::PhysicalId{facets_[i].id.value};
                throw failure;
            }
        }
        if (facets_.empty())
            return {};
        if (configuration == Configuration::Reference) {
            std::vector<Leaf> leaves;
            leaves.reserve(facets_.size());
            for (Ord i = 0; i < facets_.size(); ++i) {
                poll(stop_);
                leaves.push_back({i, box(i)});
            }
            nodes_.reserve(2 * leaves.size() - 1);
            build(leaves);
        } else {
            // Children follow their parent. Refit the reference tree bottom-up.
            for (auto it = nodes_.rbegin(); it != nodes_.rend(); ++it) {
                poll(stop_);
                it->box = it->leaves == 1 ? box(it->left)
                                          : unite(nodes_[it->left].box, nodes_[it->right].box);
            }
        }
        // A singleton has no pair visits, but its point-query leaf is required.
        if (facets_.size() == 1)
            return {};
        ContactCounts result;
        const auto count = [&](Ord, Ord) { ++result.candidates; };
        walk(0, 0, result.count_visits, count);
        if (result.candidates > budget)
            throw Failure(Code::ResourceExceeded, "aero.contact.facet_pairs");
        budget -= result.candidates;
        Count checked = 0;
        std::optional<ContactFailure> first;
        const auto inspect = [&](Ord i, Ord j) {
            ++checked;
            if (i > j)
                std::swap(i, j);
            const auto& a = facets_[i];
            const auto& b = facets_[j];
            const auto status = detail::check_pair(a, corners(i), b, corners(j));
            if (!status.valid &&
                (!first || std::pair{a.id, b.id} < std::pair{*first->first, *first->second})) {
                first = ContactFailure{Failure(Code::GeometryInvalid, "aero.contact.intersection"),
                                       configuration, a.id, b.id, status.allowed};
                first->failure.id = numeric::PhysicalId{a.id.value};
            }
        };
        walk(0, 0, result.check_visits, inspect);
        if (checked != result.candidates || result.check_visits != result.count_visits)
            throw Failure(Code::InvalidInput, "aero.contact.traversal");
        if (first)
            throw *first;
        return result;
    }

    QueryCounts qualify(const Topology& top, const ContourSample& sample, Count budget,
                        std::stop_token stop) const {
        using detail::Hit;
        QueryCounts counts{};
        const auto use = [&](Count& n) {
            poll(stop);
            if (!budget)
                throw Failure(Code::ResourceExceeded, "contour.probe.steps");
            --budget;
            ++n;
        };
        const Position *a = nullptr, *b = nullptr;
        const auto* mid = std::get_if<MidpointSample>(&sample);
        auto interior = std::get_if<InteriorSample>(&sample);
        if (mid) {
            for (auto te : top.trailing()) {
                use(counts.lookups);
                if (te.wake_source.id == mid->edge)
                    throw Failure(Code::Unsupported, "contour.probe.TE");
            }
            for (const auto& e : top.edge_owners()) {
                use(counts.lookups);
                if (e.id != mid->edge)
                    continue;
                for (const auto& p : points_) {
                    use(counts.lookups);
                    if (p.id == e.first)
                        a = &p.current;
                    if (p.id == e.last)
                        b = &p.current;
                }
                break;
            }
        } else {
            for (const auto& face : top.input().faces) {
                use(counts.lookups);
                if (face.id == interior->face && std::holds_alternative<Bound>(face.role)) {
                    a = b = &interior->point;
                    break;
                }
            }
        }
        if (!a || !b)
            throw Failure(Code::InvalidInput, "contour.probe.owner");
        std::array<detail::Integer, 3> point;
        for (Ord k = 0; k < 3; ++k) {
            for (auto x : {(*a)[k], (*b)[k]})
                if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
                    throw Failure(Code::Nonfinite, "contour.probe.point");
            point[k] = (exact((*a)[k]) + exact((*b)[k])) / 2;
        }
        bool supported = false, wake = false;
        std::optional<FacetId> invalid;
        const auto visit = [&](const auto& self, Ord i) -> void {
            use(counts.nodes);
            const auto& node = nodes_[i];
            for (Ord k = 0; k < 3; ++k)
                if (point[k] < value(node.box.low[k], k) || point[k] > value(node.box.high[k], k))
                    return;
            if (node.leaves > 1) {
                self(self, node.left);
                self(self, node.right);
                return;
            }
            use(counts.facets);
            const auto hit = detail::locate_average(corners(node.left), *a, *b);
            if (hit == Hit::None)
                return;
            const auto& facet = facets_[node.left];
            bool allowed = false;
            if (interior && facet.face == interior->face) {
                allowed = hit == Hit::Interior ||
                          (facet.child == Child::First && hit == Hit::Edge0) ||
                          (facet.child == Child::Second && hit == Hit::Edge2);
                if (allowed)
                    counts.interior_hits[facet.child == Child::Second ? 1 : 0] = facet.id;
            } else if (mid && hit != Hit::Interior && hit != Hit::Vertex) {
                const Ord k = hit == Hit::Edge0 ? 0 : hit == Hit::Edge1 ? 1 : 2;
                if (facet.geometry[k].id == mid->edge) {
                    if (std::holds_alternative<Wake>(facet.role))
                        wake = true;
                    else
                        allowed = !((facet.child == Child::First && k == 0) ||
                                    (facet.child == Child::Second && k == 2));
                    supported = supported || allowed;
                }
            }
            if (!allowed && (!invalid || facet.id < *invalid))
                invalid = facet.id;
        };
        if (!nodes_.empty())
            visit(visit, 0);
        if (wake || (mid && !supported))
            throw Failure(Code::Unsupported, "contour.probe.midpoint");
        if (invalid) {
            Failure failure(Code::GeometryInvalid, "contour.probe.contact");
            failure.id = numeric::PhysicalId{mid ? mid->edge.value : interior->face.value};
            throw ContactFailure{failure, Configuration::Current, invalid};
        }
        return counts;
    }

private:
    struct Leaf {
        Ord facet;
        Box box;
    };
    const Position& position(Ord p) const {
        return configuration_ == Configuration::Reference ? points_[p].reference
                                                          : points_[p].current;
    }
    detail::Corners corners(Ord f) const {
        const auto& p = vertices_[f];
        return {&position(p[0]), &position(p[1]), &position(p[2])};
    }
    detail::Integer value(Ord p, Ord axis) const {
        return exact(position(p)[axis]);
    }
    Box unite(Box a, const Box& b) const {
        for (Ord k = 0; k < 3; ++k) {
            if (value(b.low[k], k) < value(a.low[k], k))
                a.low[k] = b.low[k];
            if (value(b.high[k], k) > value(a.high[k], k))
                a.high[k] = b.high[k];
        }
        return a;
    }
    Box box(Ord f) const {
        const auto& v = vertices_[f];
        const auto singleton = [](Ord p) { return Box{{p, p, p}, {p, p, p}}; };
        return unite(unite(singleton(v[0]), singleton(v[1])), singleton(v[2]));
    }
    bool overlaps(const Box& a, const Box& b) const {
        for (Ord k = 0; k < 3; ++k)
            if (value(a.high[k], k) < value(b.low[k], k) ||
                value(b.high[k], k) < value(a.low[k], k))
                return false;
        return true;
    }
    Ord build(std::span<Leaf> leaves) {
        poll(stop_);
        const Ord index = nodes_.size();
        Box bounds = leaves.front().box;
        for (const auto& leaf : leaves.subspan(1))
            bounds = unite(bounds, leaf.box);
        nodes_.push_back({bounds, leaves.size(), leaves.front().facet, 0});
        if (leaves.size() > 1) {
            const auto width = [&](Ord k) {
                return value(bounds.high[k], k) - value(bounds.low[k], k);
            };
            Ord axis = 0;
            for (Ord k = 1; k < 3; ++k)
                if (width(k) > width(axis))
                    axis = k;
            const auto center = [&](const Box& b) {
                return value(b.low[axis], axis) + value(b.high[axis], axis);
            };
            const auto compare = [&](const Leaf& a, const Leaf& b) {
                poll(stop_);
                const auto x = center(a.box), y = center(b.box);
                return x == y ? a.facet < b.facet : x < y;
            };
            std::make_heap(leaves.begin(), leaves.end(), compare);
            std::sort_heap(leaves.begin(), leaves.end(), compare);
            const auto middle = leaves.size() / 2;
            nodes_[index].left = build(leaves.first(middle));
            nodes_[index].right = build(leaves.subspan(middle));
        }
        return index;
    }
    template <class Visit>
    void walk(Ord i, Ord j, Count& visits, const Visit& visit) const {
        poll(stop_);
        ++visits;
        const auto& a = nodes_[i];
        const auto& b = nodes_[j];
        if (i == j) {
            if (a.leaves > 1) {
                walk(a.left, a.left, visits, visit);
                walk(a.left, a.right, visits, visit);
                walk(a.right, a.right, visits, visit);
            }
        } else if (overlaps(a.box, b.box)) {
            if (a.leaves == 1 && b.leaves == 1)
                visit(a.left, b.left);
            else if (a.leaves > b.leaves || (a.leaves == b.leaves && i < j)) {
                walk(a.left, j, visits, visit);
                walk(a.right, j, visits, visit);
            } else {
                walk(i, b.left, visits, visit);
                walk(i, b.right, visits, visit);
            }
        }
    }
    std::span<const Point> points_;
    std::span<const Facet> facets_;
    std::stop_token stop_;
    Configuration configuration_ = Configuration::Reference;
    std::vector<Triple> vertices_;
    std::vector<Node> nodes_;
};
} // namespace

struct Contact::Index : Tree {
    using Tree::Tree;
};
std::expected<QueryCounts, ContactFailure>
Contact::qualify(const ContourSample& q, std::uint64_t steps, std::stop_token stop) const noexcept {
    try {
        return index_->qualify(*topology_, q, steps, stop);
    } catch (const ContactFailure& f) {
        return std::unexpected(f);
    } catch (const Failure& f) {
        return std::unexpected(ContactFailure{f, Configuration::Current});
    } catch (...) {
        return std::unexpected(ContactFailure{Failure(Code::PrecisionUnresolved, "contour.probe"),
                                              Configuration::Current});
    }
}

std::expected<Contact::Owner, ContactFailure>
Contact::check(Topology::Owner topology, ContactLimits limits, std::stop_token stop) noexcept {
    Configuration configuration = Configuration::Reference;
    try {
        poll(stop);
        if (!topology)
            throw Failure(Code::InvalidInput, "aero.contact.topology");
        reserve_visits(topology->facets().size(), limits);
        auto tree = std::make_shared<Index>(*topology, stop);
        auto result = std::shared_ptr<Contact>(new Contact);
        result->topology_ = std::move(topology);
        result->reference_ = tree->check(configuration, limits.facet_pairs);
        configuration = Configuration::Current;
        result->current_ = tree->check(configuration, limits.facet_pairs);
        poll(stop);
        result->index_ = std::move(tree);
        return Owner(std::move(result));
    } catch (const ContactFailure& f) {
        return std::unexpected(f);
    } catch (const Failure& f) {
        return std::unexpected(ContactFailure{f, configuration});
    } catch (const std::overflow_error&) {
        return std::unexpected(ContactFailure{
            Failure(Code::PrecisionUnsupported, "aero.contact.integer"), configuration});
    } catch (const std::bad_alloc&) {
        return std::unexpected(
            ContactFailure{Failure(Code::ResourceExceeded, "aero.contact.storage"), configuration});
    } catch (const std::length_error&) {
        return std::unexpected(
            ContactFailure{Failure(Code::ResourceExceeded, "aero.contact.size"), configuration});
    } catch (...) {
        return std::unexpected(
            ContactFailure{Failure(Code::InvalidInput, "aero.contact"), configuration});
    }
}
} // namespace uvlas::aero
