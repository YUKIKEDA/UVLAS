#pragma once

#include "aero/topology.hpp"

namespace uvlas::aero {
enum class Configuration { Reference, Current };
enum class Shared { None, Vertex, Edge, MultipleVertices, MultipleEdges };

struct ContactFailure {
    numeric::Failure failure;
    Configuration configuration;
    std::optional<FacetId> first{}, second{};
    Shared allowed = Shared::None;
};

// Independent bounds on the number of BVH node pairs and narrow tests,
// accumulated across both configurations, not allocator or CPU time limits.
struct ContactLimits {
    std::uint64_t node_pairs, facet_pairs;
};

struct ContactCounts {
    std::uint64_t count_visits{}, check_visits{}, candidates{};
};

struct InteriorSample {
    FaceId face;
    Position point;
};
struct MidpointSample {
    EdgeId edge;
};
using ContourSample = std::variant<InteriorSample, MidpointSample>;
struct QueryCounts {
    std::uint64_t nodes, facets, lookups;
    // A free station may be exactly on the interior, or both children
    // on the prescribed diagonal, of its own physical bound panel.
    std::array<std::optional<FacetId>, 2> interior_hits{};
};
// Certifies closed-triangle intersections at two snapshots only. Does not
// certify the deformation path, surface parameterization or induced velocity.
class Contact final {
public:
    using Owner = std::shared_ptr<const Contact>;
    static std::expected<Owner, ContactFailure>
    check(Topology::Owner topology, ContactLimits limits, std::stop_token stop = {}) noexcept;
    // For real positive-radius closed contours only. Does not weaken
    // the explicit material support required by general P1 evaluation.
    [[nodiscard]] std::expected<QueryCounts, ContactFailure>
    qualify(const ContourSample&, std::uint64_t steps, std::stop_token = {}) const noexcept;
    Contact(const Contact&) = delete;
    Contact& operator=(const Contact&) = delete;
    const Topology& topology() const& noexcept {
        return *topology_;
    }
    ContactCounts reference() const noexcept {
        return reference_;
    }
    ContactCounts current() const noexcept {
        return current_;
    }

private:
    Contact() = default;
    struct Index;
    std::shared_ptr<const Index> index_;
    Topology::Owner topology_;
    ContactCounts reference_, current_;
};
} // namespace uvlas::aero
