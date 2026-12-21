#pragma once
#include "numeric/failure.hpp"

#include <cstdint>
#include <optional>

namespace uvlas::aero::detail {
enum class Admission { Estimate, RequireProvenBound };
struct P1Cost {
    std::uint64_t steps{}, workspace_bytes{}, result_bytes{}, boost_forecast{};
    bool operator==(const P1Cost&) const = default;
};
struct P1Limits {
    P1Cost capacity;
    Admission mode;
};
struct P1Usage {
    P1Cost reservation{};
    std::uint64_t steps{}, contour_calls{}, analytic_calls{}, gauss_calls{};
};
struct KernelProgram {
    std::uint64_t steps{}, jet_slots{}, scalar_slots{}, exact_slots{};
    bool operator==(const KernelProgram&) const = default;
};
struct KernelSchedule {
    KernelProgram contour, analytic, gauss, sample;
    std::uint64_t jet_bytes, scalar_bytes, exact_bytes, header_bytes;
    bool operator==(const KernelSchedule&) const = default;
};
// P1 kernel budget only. Count all cold local evaluations, including
// the diagnostics in the discarded 8 x 8 rule. Workspace is sequential.
[[nodiscard]] const KernelSchedule& kernel_schedule();
[[nodiscard]] numeric::Result<P1Cost> plan_p1(std::uint64_t contours, std::uint64_t wake,
                                              std::uint64_t queries = 1) noexcept;
} // namespace uvlas::aero::detail
