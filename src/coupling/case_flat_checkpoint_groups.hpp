#pragma once

#include "io/checkpoint_fingerprints.hpp"

#include <uvlas/core/resource_plan.hpp>

namespace uvlas::coupling::detail {
class CasePgFlatReplayState;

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
    prepare(const io::SiCase&, const CasePgFlatReplayState&, core::ResourcePlan&, core::Operation,
            const std::stop_token&) noexcept;

    [[nodiscard]] static core::Result<io::SourceDigest>
    version_digest(core::ResourcePlan&, core::Operation, const std::stop_token&) noexcept;

    /// Reacquire views after moving. Framing a moved-from owner returns InvalidInput.
    [[nodiscard]] Groups groups() const& noexcept;
    [[nodiscard]] Groups groups() const&& = delete;

private:
    struct Entry {
        io::SourceDigest digest{};
        io::detail::CheckpointFingerprintRecord record{};
    };
    explicit CaseFlatCheckpointGroups(core::PlannedBuffer<Entry>&& inputs) noexcept
        : inputs_(std::move(inputs)) {}
    core::PlannedBuffer<Entry> inputs_;
};
} // namespace uvlas::coupling::detail
