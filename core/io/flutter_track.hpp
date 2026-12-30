#pragma once
#include "io/flutter_extraction.hpp"
#include "io/flutter_mode.hpp"
#include "io/flutter_queue.hpp"
#include "numeric/multiplier_rates.hpp"

#include <functional>
#include <list>

namespace uvlas::io {
// A point records checked right pairs. An edge records all admissible
// displacement matches, never a unique physical mode ID or stability.
struct TrackedSpectrum {
    FlutterTrial trial;
    std::vector<CheckedMode> roots;
    std::vector<FlutterMode> modes;
    std::vector<numeric::RootGroup> from_parent;
    std::vector<numeric::AngleDecision> angles; // same ordering as from_parent
    std::optional<CaseHistory::Regularity> regularity;
};
class FlutterTrack final {
    std::list<TrackedSpectrum> points_;
    std::uint64_t retained_{};
    structure::PgTraceLimits cap_;
    numeric::SearchLimits matching_;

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
};
} // namespace uvlas::io
