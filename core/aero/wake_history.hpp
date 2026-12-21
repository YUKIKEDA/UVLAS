#pragma once
#include "aero/wake.hpp"

namespace uvlas::aero::detail {
// Internal continuation stencil only. InitialRate, accepted load / rate
// witnesses and cross-physics acceptance belong to the coupled state.
struct WakeHistoryKey {
    GrowthModel model;
    ReleaseEpoch epoch; // physical time is epoch * exact step
    numeric::Generation generation;
};
struct WakeHistoryLimits {
    std::uint64_t bytes; // entire serialized block, including SHA-256
    GrowthLimits growth;
};
using WakeBytes = std::vector<unsigned char>;
[[nodiscard]] numeric::Result<WakeBytes> save_wake_history(const WakeGrowth&, numeric::Generation,
                                                           WakeHistoryLimits,
                                                           std::stop_token stop = {}) noexcept;
/// Supply the current bound-only geometry rebuilt from the structural
/// parent. Material positions and owner mappings are checked on replay.
[[nodiscard]] numeric::Result<WakeGrowth::Owner>
restore_wake_history(WakeHistoryKey, Contact::Owner bound, std::span<const unsigned char>,
                     WakeHistoryLimits, std::stop_token stop = {}) noexcept;
} // namespace uvlas::aero::detail
