#pragma once
#include "numeric/failure.hpp"
#include "numeric/precision.hpp"

#include <array>
#include <compare>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <stop_token>
#include <variant>
#include <vector>

namespace uvlas::aero {
template <class Tag>
struct Id {
    std::uint64_t value;
    auto operator<=>(const Id&) const = default;
};
using PointId = Id<struct PointTag>;
using EdgeId = Id<struct EdgeTag>;
using FacetId = Id<struct FacetTag>;
using FaceId = Id<struct FaceTag>;
using BandId = Id<struct BandTag>;
using MapId = Id<struct MapTag>;
using ReleaseEpoch = Id<struct EpochTag>;
using Position = std::array<numeric::WordPair, 3>;

struct Point {
    PointId id;
    MapId map;
    std::uint64_t map_version;
    Position reference, current; // m, exact sum of the two words
    std::optional<PointId> alias_of{};
};

struct Edge {
    EdgeId id;
    PointId from, to; // local orientation before normalization
    std::optional<EdgeId> alias_of{};
};

struct DirectedEdge {
    EdgeId id;
    int sign; // +1 along the supplied edge, -1 against it
    bool operator==(const DirectedEdge&) const = default;
};

struct Triangle {
    FacetId id;
    std::array<PointId, 3> vertices;
    std::array<DirectedEdge, 3> boundary;
};

struct Quad {
    std::array<FacetId, 2> children;
    std::array<PointId, 4> vertices;      // front left, front right, rear right, rear left
    std::array<DirectedEdge, 4> boundary; // cyclic 0->1->2->3->0
    DirectedEdge diagonal;                // 0->2
};

struct Bound {};
struct Wake {
    BandId band;
};
using Role = std::variant<Bound, Wake>;
struct Face {
    FaceId id;
    Role role;
    std::variant<Triangle, Quad> shape;
};

struct TopologyInput {
    std::span<const Point> points;
    std::span<const Edge> edges;
    std::span<const Face> faces;
    // Canonical edge ID and wake source sign relative to ascending endpoint IDs.
    std::span<const DirectedEdge> trailing;
};

struct CanonicalEdge {
    EdgeId id;
    PointId first, last; // D1 column (-1,+1)
    int local_sign;
};

enum class Child { Single, First, Second };
struct Facet {
    FacetId id;
    FaceId face;
    Role role;
    Child child;
    std::array<PointId, 3> vertices;
    std::array<DirectedEdge, 3> geometry;  // D2^G in ascending endpoint bases
    std::array<DirectedEdge, 3> induction; // D2^I
};

struct Attached {
    PointId point;
    auto operator<=>(const Attached&) const = default;
};
struct Material {
    PointId point;
    ReleaseEpoch epoch;
    auto operator<=>(const Material&) const = default;
};
using WakePoint = std::variant<Attached, Material>;
struct TrailingEdge {
    DirectedEdge wake_source;
    FaceId bound_face;
    int transfer; // signed sparse reference to the physical face coefficient
    std::array<numeric::Index, 2> owners; // in wake source order
};

// Certifies connectivity only. Contact and material map qualifications are separate.
class Topology final {
public:
    using Owner = std::shared_ptr<const Topology>;
    static numeric::Result<Owner> build(TopologyInput input, std::stop_token stop = {}) noexcept;
    Topology(const Topology&) = delete;
    Topology& operator=(const Topology&) = delete;

    TopologyInput input() const& noexcept;
    std::span<const PointId> point_owners() const& noexcept {
        return points_;
    }
    std::span<const CanonicalEdge> edge_owners() const& noexcept {
        return edges_;
    }
    std::span<const Facet> facets() const& noexcept {
        return facets_;
    }
    std::span<const TrailingEdge> trailing() const& noexcept {
        return trailing_;
    }
    std::span<const Attached> attached() const& noexcept {
        return attached_;
    }
    numeric::Result<Material> release(numeric::Index owner, ReleaseEpoch epoch) const noexcept;

private:
    Topology() = default;
    std::vector<Point> raw_points_;
    std::vector<Edge> raw_edges_;
    std::vector<Face> raw_faces_;
    std::vector<DirectedEdge> raw_trailing_;
    // The two owner arrays retain input order. Facets and release owners are sorted by ID.
    std::vector<PointId> points_;
    std::vector<CanonicalEdge> edges_;
    std::vector<Facet> facets_;
    std::vector<TrailingEdge> trailing_;
    std::vector<Attached> attached_;
};
} // namespace uvlas::aero
