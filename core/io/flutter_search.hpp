#pragma once
#include "io/static_files.hpp"

namespace uvlas::io {
// Search data only. Preserve input order, overlaps and gaps. In particular,
// a lower endpoint of zero is representable even when no free seed exists.
struct FlutterInterval {
    Rational lower, upper;
};
struct FlutterContinuation {
    Rational minimum, initial, maximum, speed_scale;
    std::uint64_t maximum_points, maximum_retries;
    bool enable_at_limit;
};
struct FlutterBranch {
    std::uint64_t id;
    std::optional<FlutterContinuation> sweep;
};
struct FlutterSearch {
    InputDocument::Identity source, requirements;
    Rational step;
    std::vector<FlutterInterval> intervals;
    std::vector<FlutterBranch> branches;
    Rational speed_absolute, speed_relative, growth_budget;
    std::uint64_t maximum_points, maximum_retries;
    Rational mac_minimum, eigenvalue_absolute, eigenvalue_relative;
    ConvertedQuantity subspace_angle_maximum; // retains symbolic degrees
    std::vector<std::uint64_t> physical_observations, covered_branches, mode_observations;
    Rational angle_coefficient; // original value in subspace_angle_maximum.original.units()
};
// No mechanical preparation, eigen certification, or solver admission.
[[nodiscard]] numeric::Result<FlutterSearch>
read_flutter_search(const FieldCatalog&, const InputDocument&, const StaticPlateLimits&,
                    DocumentBudget&, const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<FlutterSearch>
prepare_flutter_search(const CheckedCase&, const std::filesystem::path&, const StaticFileLimits&,
                       const std::stop_token& = {}) noexcept;
struct FlutterProgress {
    std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    std::uint64_t iterations{};
};
// One explicit reference-seeded point inside the Case search domain.
// This alone says nothing about continuation or a branch's coverage.
[[nodiscard]] numeric::Result<StaticInput>
prepare_flutter_point(const CheckedCase&, const std::filesystem::path&, const StaticFileLimits&,
                      std::uint64_t branch, const Rational& speed, const std::stop_token& = {},
                      FlutterProgress = {}) noexcept;
} // namespace uvlas::io
