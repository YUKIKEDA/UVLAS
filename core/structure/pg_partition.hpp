#pragma once
#include "structure/pg_reference.hpp"

#include <string>

namespace uvlas::structure {
struct PgLayer {
    std::uint64_t id;
    Rational lower, upper;
};
struct PgNamedSegment {
    std::string name;
    PgPoint start, end;
};
struct PgRefinement {
    std::uint64_t id{}, version{};
    PgPoint start, end;
};
struct PgMesh {
    std::vector<PgPoint> nodes;
    std::vector<Rational> thickness;
    std::vector<std::array<std::size_t, 3>> triangles;
    std::vector<PgLayer> layers;
    std::vector<PgNamedSegment> boundaries;
    std::vector<PgRefinement> cuts;
};
struct PgPartitionLimits {
    std::uint64_t lines, vertices, pieces, records, visits, integer_bits, text_bytes;
};
enum class PgLineKind : std::uint8_t { Domain, Mesh, Named, Cut, VertexS, VertexT, CellS, CellT };
struct PgLineOrigin {
    PgLineKind kind;
    std::size_t index;
};
struct PgSupportLine {
    std::array<boost::multiprecision::cpp_int, 3> coefficients;
    std::vector<PgLineOrigin> sources;
};
struct PgIntersection {
    std::size_t first, second, vertex;
};
struct PgPiece {
    unsigned cell_s, cell_t;
    std::size_t component, material_triangle;
    std::vector<std::size_t> vertices; // CCW from least vertex
    Rational area;
};
struct PgSegmentOrigin {
    std::size_t index;
    bool forward; // direction of the input relative to the atomic edge
};
struct PgAtomicEdge {
    std::size_t first{}, second{}; // ascending indices
    std::optional<std::size_t> left, right;
    std::optional<PgSegmentOrigin> domain;
    std::vector<PgSegmentOrigin> named;
};
struct PgIntegrationTriangle {
    std::size_t piece;
    std::array<std::size_t, 3> vertices;
    Rational twice_area;
};
struct PgHorizontalFace {
    std::size_t volume;
    bool upper, exterior;
    Rational zeta;
};
struct PgLateralFace {
    std::size_t edge, piece, layer_index;
    PgPoint delta; // CCW; outward chart conormal is (delta.t,-delta.s)
    Rational start_thickness, end_thickness;
    std::size_t volume{};
    PgPoint start_uv, end_uv; // local u,v in the matching volume triangle
};
struct PgContact {
    std::size_t domain_edge{};
    PgPoint start, end; // equality denotes point contact
};
struct PgCellPartition {
    Rational area;
    std::size_t components{};
    std::vector<PgContact> contacts;
};
struct PgPartitionData {
    std::array<unsigned char, 32> identity{};
    PgGraph graph;
    std::vector<PgPoint> domain;
    bool clockwise{};
    PgMesh mesh;
    std::vector<PgSupportLine> lines;
    std::vector<PgIntersection> intersections;
    std::vector<PgPoint> vertices;
    std::vector<PgPiece> pieces;
    std::vector<PgAtomicEdge> edges;
    std::vector<PgCellPartition> cells;
    std::vector<PgIntegrationTriangle> triangles;
    // Triangle-major, then layer. Each volume has two horizontal traces.
    std::vector<PgVolumeTriangle> volumes;
    std::vector<PgHorizontalFace> horizontal;
    std::vector<PgLateralFace> lateral;
    std::uint64_t visits{}, records{};
};
class PgPartition {
public:
    // Uses the actual ranked graph and simple polygon as the activity
    // witness. Bounds count arrangement records, not heap or RSS bytes.
    [[nodiscard]] static numeric::Result<PgPartition>
    make(const PgRank&, const PgMesh&, PgPartitionLimits,
         const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PgPartitionData& data() const& noexcept {
        return data_;
    }
    [[nodiscard]] const PgPartitionData& data() const&& = delete;
    PgPartition(PgPartition&&) noexcept = default;
    PgPartition& operator=(PgPartition&&) noexcept = default;

private:
    PgPartition() = default;
    PgPartitionData data_{};
};
} // namespace uvlas::structure
