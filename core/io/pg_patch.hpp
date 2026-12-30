#pragma once
#include "io/schema.hpp"
#include "structure/pg_partition.hpp"
#include "structure/pg_spar.hpp"
#include "structure/pg_wing_mass.hpp"

namespace uvlas::io {
struct PgPatchLimits {
    SiMapLimits match;
    QuantityLimits quantity;
    std::uint64_t actions;
    structure::PgLimits dictionary;
    structure::PgRankLimits rank;
    structure::PgPartitionLimits partition;
};
struct PgPatchIssue {
    std::optional<std::int64_t> node;
    std::optional<SiMapIssue> requirements;
};
// Local geometry evidence only. No material qualification, support, continuity
// equations, assembly or approval of a physical Case is implied.
struct PgCasePatch {
    InputDocument::Identity source, requirements;
    std::uint64_t shell, geometry;
    structure::PgFrame frame;
    structure::PgRank rank;
    structure::PgPartition partition;
};
[[nodiscard]] numeric::Result<PgCasePatch> prepare_pg_patch(const FieldCatalog&,
                                                            const InputDocument& requirements,
                                                            std::uint64_t shell, PgPatchLimits,
                                                            DocumentBudget&, std::stop_token,
                                                            std::optional<PgPatchIssue>&) noexcept;
// Mass-only view of one axis-aligned trapezoid. Verifies uniform SI
// density, thickness and full layer coverage, without a rank computation.
[[nodiscard]] numeric::Result<structure::shell::WingTile>
read_wing_tile(const FieldCatalog&, const InputDocument& requirements, std::uint64_t shell,
               PgPatchLimits, DocumentBudget&, std::stop_token,
               std::optional<PgPatchIssue>&) noexcept;
// Explicit slot ownership: row-major, from root then leading edge.
// File order and rounded coordinates do not establish connectivity.
struct PgSkinLayout {
    unsigned rows, columns;
    std::span<const std::uint64_t> shells;
};
struct PgTileBinding {
    std::uint64_t shell, geometry;
    std::vector<structure::PgLayer> layers;
};
struct PgCaseSkin {
    unsigned rows, columns;
    std::vector<structure::shell::WingTile> tiles;
    std::vector<PgTileBinding> bindings;
    [[nodiscard]] structure::shell::WingGrid
    grid(const structure::shell::Scalar& tolerance) const& {
        return {tiles, rows, columns, tolerance};
    }
    structure::shell::WingGrid grid(const structure::shell::Scalar&) const&& = delete;
};
struct PgCaseSkins {
    InputDocument::Identity source, requirements;
    std::vector<PgCaseSkin> skins;
};
// Read disjoint named groups against a single SI match. Unselected
// members, material stiffness, supports and joints are not qualified.
[[nodiscard]] numeric::Result<PgCaseSkins>
read_wing_skins(const FieldCatalog&, const InputDocument& requirements,
                std::span<const PgSkinLayout>, PgPatchLimits, DocumentBudget&, std::stop_token,
                std::optional<PgPatchIssue>&) noexcept;
struct PgSparLayout {
    std::size_t skin;
    std::span<const std::uint64_t> beams; // along positive material span
    structure::shell::WingSkin profile;
    structure::shell::WingSpar front;
    structure::shell::Scalar density, coordinate_tolerance;
};
struct PgCaseSpar {
    PgCaseSkins skins;
    structure::shell::PgSparMesh mesh;
    structure::beam::Rectangle rectangle;
    std::vector<std::uint64_t> beams, welds; // in span order
};
// A single prismatic chain, connected end-to-start or equivalently
// start-to-end with reversed targets. All joints are identity welds.
// Initial strain, viscosity and residual energy must be zero.
[[nodiscard]] numeric::Result<PgCaseSpar>
read_wing_spar(const FieldCatalog&, const InputDocument& requirements,
               std::span<const PgSkinLayout>, const PgSparLayout&, PgPatchLimits, DocumentBudget&,
               std::stop_token, std::optional<PgPatchIssue>&) noexcept;
// Explicit trim layout in SI, outside FD-03. Member IDs name the
// continuous rear web followed by the ribs in increasing span order.
struct PgWebLayout {
    std::uint64_t material;
    std::span<const std::uint64_t> members;
    structure::shell::Scalar fraction, thickness, depth;
    std::span<const structure::shell::WingRib> ribs;
};
struct PgWebMass {
    std::uint64_t member;
    structure::shell::MassMoments moments;
    std::optional<structure::shell::WingRib> rib;
};
struct PgCaseWeb {
    PgCaseSpar spar;
    std::uint64_t material;
    structure::shell::Isotropic law;
    structure::shell::Scalar density;
    structure::shell::WebSection section;
    structure::shell::Scalar root_split;
    std::vector<PgWebMass> members; // excludes skins and beam
};
[[nodiscard]] numeric::Result<PgCaseWeb>
read_wing_web(const FieldCatalog&, const InputDocument& requirements, std::span<const PgSkinLayout>,
              const PgSparLayout&, const PgWebLayout&, PgPatchLimits, DocumentBudget&,
              std::stop_token, std::optional<PgPatchIssue>&) noexcept;
} // namespace uvlas::io
