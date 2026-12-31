#pragma once
#include "io/static_input.hpp"

namespace uvlas::io::speed_detail {
struct Point {
    const Rational& speed;
    std::chrono::steady_clock::time_point start;
    std::uint64_t iterations;
    std::optional<std::uint64_t> flutter_branch{};
    std::optional<numeric::ExecutionLimit> window{};
};
[[nodiscard]] numeric::Result<PrescribedInput> prepare(std::span<const std::byte>,
                                                       std::span<const std::byte>,
                                                       const StaticInputLimits&, const Point&,
                                                       const std::stop_token&) noexcept;
[[nodiscard]] aero::Position wind(const PlateFields&, const FieldCatalog&, const Rational&,
                                  ExactLimits, Rational* gap = nullptr);
[[nodiscard]] aero::Position project(PlateFields&, const FieldCatalog&, const Rational&,
                                     ExactLimits);
} // namespace uvlas::io::speed_detail
