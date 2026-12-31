#pragma once
#include "io/critical_intervals.hpp"
#include "io/flutter_conjugates.hpp"
#include "io/flutter_mode.hpp"
#include "io/flutter_queue.hpp"
#include "numeric/multiplier_rates.hpp"

#include <functional>
#include <list>

namespace uvlas::io {
struct ModeBinding;
// A point records checked right pairs. An edge records all admissible
// displacement matches, never a unique physical mode ID or stability.
struct TrackedSpectrum {
    FlutterTrial trial;
    std::vector<CheckedMode> roots;
    std::vector<FlutterMode> modes;
    std::vector<numeric::RootGroup> from_parent;
    std::vector<numeric::AngleDecision> angles; // same ordering as from_parent
    std::optional<CaseHistory::Regularity> regularity;
    ConjugateInventory conjugates{};
};
struct ModeQualification {
    std::optional<Rational> uncertainty;
    bool eligible{};
};
class FlutterTrack final {
    std::list<TrackedSpectrum> points_;
    std::uint64_t retained_{};
    structure::PgTraceLimits cap_;
    numeric::SearchLimits matching_;
    template <class Source, class Roots>
    numeric::Result<void> extend(const FlutterSearch&, const FlutterTrial&,
                                 const FlutterMode::Frame&, numeric::EigenStamp, const Source&,
                                 std::size_t, Roots&, const std::stop_token&,
                                 std::optional<CaseHistory::Regularity>) noexcept;

public:
    // Callbacks inspect the actual checked roots. They cannot replace rates,
    // parentage, MAC groups or angles. Missing evidence never proves a sign.
    using Qualify =
        std::function<numeric::Result<ModeQualification>(const TrackedSpectrum&, std::size_t)>;
    using Confirm = std::function<numeric::Result<bool>(const TrackedSpectrum&, std::size_t,
                                                        const TrackedSpectrum&, std::size_t)>;
    [[nodiscard]] numeric::Result<CriticalScan> scan(std::uint64_t seed, FlutterQueueLimits,
                                                     const Qualify&, const Confirm&,
                                                     const std::stop_token& = {}) const noexcept;
    // The confirmation concerns a whole subspace. It cannot supply an
    // ordering or authorize any association between individual members.
    using ConfirmGroup = std::function<numeric::Result<bool>(
        const TrackedSpectrum&, const TrackedSpectrum&, const numeric::RootGroup&)>;
    [[nodiscard]] numeric::Result<GroupCriticalScan>
    scan_groups(std::uint64_t seed, FlutterQueueLimits, const Qualify&, const ConfirmGroup&,
                const std::stop_token& = {}) const noexcept;

private:
    template <class Scan, class Link>
    [[nodiscard]] numeric::Result<Scan> scan_chain(std::uint64_t, FlutterQueueLimits,
                                                   const Qualify&, const Link&,
                                                   const std::stop_token&) const noexcept;

public:
    using Check = std::function<numeric::Result<CheckedMode>(std::size_t)>;
    FlutterTrack(structure::PgTraceLimits cap, numeric::SearchLimits matching) noexcept
        : cap_(cap), matching_(matching) {}
    [[nodiscard]] const auto& points() const& noexcept {
        return points_;
    }
    const std::list<TrackedSpectrum>& points() const&& = delete;
    [[nodiscard]] numeric::Result<void>
    append(const FlutterSearch&, const FlutterTrial&, const CaseHistory&, numeric::EigenStamp,
           std::size_t count, const Check&, const std::stop_token& = {},
           std::optional<CaseHistory::Regularity> = {}) noexcept;
    // Consume checked roots from restore_mode_chunk. The journal, static SI
    // input, and any regularity proof have been verified by the caller.
    [[nodiscard]] numeric::Result<void>
    restore(const FlutterSearch&, const StaticInput&, const ModeBinding&,
            const numeric::ExecutionBudget&, std::vector<CheckedMode>&&,
            const std::stop_token& = {}, std::optional<CaseHistory::Regularity> = {}) noexcept;
};
} // namespace uvlas::io
