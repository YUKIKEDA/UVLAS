#pragma once

#include "io/checkpoint_fingerprints.hpp"

#include <uvlas/core/resource_plan.hpp>

namespace uvlas::structure::detail {
class PgFlatReducedSystem;
}

namespace uvlas::coupling::detail {
class CasePgChart;
class CasePgFlatPreparedPatch;
class CasePgFlatIterate;
struct CasePgFlatTrialLimits;

/// Physical structural-static inputs at the reference Newton seed. Records
/// borrow only this owner's storage. The I/O layer adds the Case, SI request,
/// resume budget and container fields in canonical order.
class CaseFlatCheckpointGroups {
public:
    using Groups = std::array<io::detail::CheckpointFingerprintGroup,
                              io::detail::checkpoint_fingerprint_members.size()>;
    CaseFlatCheckpointGroups(CaseFlatCheckpointGroups&&) noexcept = default;
    CaseFlatCheckpointGroups& operator=(CaseFlatCheckpointGroups&&) noexcept = default;

    [[nodiscard]] static core::Result<CaseFlatCheckpointGroups>
    prepare(const io::SiCase&, const CasePgChart&, const CasePgFlatPreparedPatch&,
            const CasePgFlatIterate&, const structure::detail::PgFlatReducedSystem&,
            const CasePgFlatTrialLimits&, core::ResourcePlan&, core::Operation,
            const std::stop_token&) noexcept;

    [[nodiscard]] Groups groups() const& noexcept;
    [[nodiscard]] Groups groups() const&& = delete;

private:
    struct Entry {
        io::SourceDigest digest;
        io::detail::CheckpointFingerprintRecord record;
    };
    explicit CaseFlatCheckpointGroups(core::PlannedBuffer<Entry>&& inputs) noexcept
        : inputs_(std::move(inputs)) {}
    core::PlannedBuffer<Entry> inputs_;
};
} // namespace uvlas::coupling::detail
