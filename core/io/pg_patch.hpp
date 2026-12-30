#pragma once
#include "io/schema.hpp"
#include "structure/pg_partition.hpp"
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
} // namespace uvlas::io
