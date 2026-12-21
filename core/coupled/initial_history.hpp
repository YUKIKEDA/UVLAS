#pragma once
#include "coupled/initial_j1.hpp"

namespace uvlas::coupled::j1 {
// Internal t=0 block for initialize_empty. Includes external Cartesian
// loads, wind and its time derivative. The model is supplied independently.
using InitialHistory = std::vector<unsigned char>;
struct InitialHistoryLimits {
    ParentHistoryLimits blocks;
    std::uint64_t bytes; // entire record including the common digest
};
[[nodiscard]] numeric::Result<InitialHistory>
save_initial_history(const TransientModel&, const InitialForcing&, const InitialSolution&,
                     const InitialLimits&, InitialHistoryLimits,
                     const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<InitialSolution>
restore_initial_history(const TransientModel&, std::span<const unsigned char>, const InitialLimits&,
                        InitialHistoryLimits, const std::stop_token& stop = {},
                        const InitialForcing* expected_start = nullptr) noexcept;
} // namespace uvlas::coupled::j1
