#pragma once
#include "structure/pg_dynamics.hpp"

namespace uvlas::structure::shell {
// Internal fixed-chart history block. Neither a checkpoint container nor
// certification of nonlinear acceptance, coupled loads or model compatibility.
enum class PlatePhase : std::uint64_t { Start, First, Regular };
struct PlateHistoryKey {
    numeric::Generation epoch;
    Rational time;
    PlatePhase phase;
};
struct HistoryLimits {
    std::uint64_t payload_bytes; // includes the digest
    PgTraceLimits storage;       // history storage, visits and rational widths
    PgTraceLimits chart;         // per chart action
};
struct PlateRestart {
    PlateHistory current, previous;
    std::optional<PlateHistory> witness; // third sample for the saved derivative
    PgValues acceleration, kinematic;    // startup has no BDF kinematic defect
    [[nodiscard]] PlateStencil next() const& noexcept {
        return {current, previous};
    }
    PlateStencil next() const&& = delete;
};
using PlateBytes = std::vector<unsigned char>;
[[nodiscard]] numeric::Result<PlateBytes>
save_plate_history(const DynamicPlate&, const PlateHistoryKey&, const PlateStart&, HistoryLimits,
                   const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<PlateBytes>
save_plate_history(const DynamicPlate&, const PlateHistoryKey&, const DynamicAction&, PlateStencil,
                   HistoryLimits, const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<PlateRestart>
restore_plate_history(const DynamicPlate&, const PlateHistoryKey&, std::span<const unsigned char>,
                      HistoryLimits, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure::shell
