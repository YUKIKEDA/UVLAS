#pragma once
#include "io/static_files.hpp"
#include "io/static_observations.hpp"
#include "structure/pg_equilibrium.hpp"
namespace uvlas::io {
struct TractionRun {
    StaticObservations observations, comparison;
    numeric::ExecutionRecord execution;
};
[[nodiscard]] numeric::Result<TractionRun>
run_traction_plate(const CheckedCase&, const TractionInput&, const ObservationLimits&,
                   unsigned factor_bits, const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
