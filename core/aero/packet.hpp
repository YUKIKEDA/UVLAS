#pragma once

#include "aero/induction.hpp"

#include <atomic>
#include <cstddef>
#include <memory>
#include <memory_resource>
#include <vector>

namespace uvlas::aero::detail {
struct GeometryContext {
    Id<struct ModelTag> model;
    Id<struct ReferenceTag> reference;
    Id<struct CurrentTag> current;
    Id<struct ConnectivityTag> connectivity;
    Id<struct MappingTag> mapping;
    Id<struct CoreTag> kernel;
    Id<struct RadiusTag> radius;
    Id<struct PrecisionTag> precision;
    Id<struct NumericalTag> numerical;
    double time;
    bool operator==(const GeometryContext&) const = default;
};
struct GeometryKey {
    GeometryContext context;
    std::array<unsigned char, 32> digest;
    bool operator==(const GeometryKey&) const = default;
};
[[nodiscard]] numeric::Result<GeometryKey> identify(const Contact::Owner&, numeric::WordPair,
                                                    GeometryContext, std::stop_token = {}) noexcept;
enum class Separation { Near, Boundary, Far };
enum class Projection { Outside, Vertex, Edge, Interior };
struct GeometryAccuracy {
    P1Precision precision;
    double width;
};
struct GeometryCost {
    std::uint64_t workspace_bytes, result_bytes, boost_forecast, steps, predicate_steps;
};
struct GeometryLimits {
    GeometryCost capacity;
    Admission mode;
};
struct GeometryData {
    P1Query source;
    GeometryKey key;
    GeometryAccuracy accuracy;
    Support support, nearest;
    Incidence incidence;
    Projection projection;
    Separation separation;
    int plane_sign, work_exponent;
    unsigned minimum_mask;
    std::array<P1Enclosure, 3> position, normal, area;
    P1Enclosure length, distance, radius;
    GeometryCost usage;
    // Local only: no structural mapping, velocity or global loading qualification.
};
class GeometryWorkspace;
class GeometryPacket final {
    struct Factory {
    private:
        Factory() noexcept = default;
        friend class GeometryWorkspace;
    };

public:
    using Owner = std::shared_ptr<const GeometryPacket>;
    explicit GeometryPacket(Factory) noexcept {}
    GeometryPacket(const GeometryPacket&) = delete;
    GeometryPacket& operator=(const GeometryPacket&) = delete;
    const GeometryData& data() const& noexcept {
        return data_;
    }
    const GeometryData& data() const&& = delete;
    [[nodiscard]] numeric::Result<P1Result> evaluate(const GeometryKey&, P1Accuracy,
                                                     std::stop_token = {}) const noexcept;

private:
    GeometryData data_{};

    friend class GeometryWorkspace;
};
// The resolved original expression is reused, never the rounded packet
// center. This workspace contains no pointers borrowed by the result.
class P1Workspace final {
public:
    P1Workspace() noexcept;
    explicit P1Workspace(std::pmr::memory_resource&) noexcept;
    ~P1Workspace();
    P1Workspace(const P1Workspace&) = delete;
    P1Workspace& operator=(const P1Workspace&) = delete;
    [[nodiscard]] numeric::Result<P1Result> evaluate(const GeometryPacket&, const GeometryKey&,
                                                     P1Accuracy, std::stop_token = {}) noexcept;

private:
    struct Scratch;
    std::pmr::vector<Scratch> scratch_;
    std::atomic_flag busy_{};
};
class GeometryWorkspace final {
public:
    // A custom workspace allocator must outlive this workspace only.
    GeometryWorkspace() noexcept;
    explicit GeometryWorkspace(std::pmr::memory_resource&) noexcept;
    ~GeometryWorkspace();
    GeometryWorkspace(const GeometryWorkspace&) = delete;
    GeometryWorkspace& operator=(const GeometryWorkspace&) = delete;
    [[nodiscard]] static numeric::Result<GeometryCost> plan(const Contact::Owner&) noexcept;
    [[nodiscard]] numeric::Result<GeometryPacket::Owner> prepare(const P1Query&, const GeometryKey&,
                                                                 GeometryContext, GeometryAccuracy,
                                                                 GeometryLimits,
                                                                 std::stop_token = {}) noexcept;

private:
    struct Scratch;
    std::pmr::vector<Scratch> scratch_;
    std::atomic_flag busy_{};
};
} // namespace uvlas::aero::detail
