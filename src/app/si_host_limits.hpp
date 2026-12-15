#pragma once

#include "validate_case.hpp"

#include <uvlas/io/si_case.hpp>

namespace uvlas::app {
inline constexpr std::uint64_t si_host_bytes = 256ULL * 1024 * 1024;
inline constexpr std::uint64_t si_host_path_bytes = 4096;
inline constexpr std::uint64_t si_host_output_bytes = case_manifest_max_bytes;

/// Host admission for the SI inventory and explicit conversion requests.
/// These bounds grant no unit scale, tolerance or solution accuracy.
inline io::SiLimits si_host_limits(const std::stop_token& stop = {}) noexcept {
    constexpr auto digits = case_manifest_max_bytes;
    constexpr auto nodes = case_manifest_max_nodes;
    return {{case_manifest_max_bytes, nodes, nodes, case_manifest_max_depth, digits, nodes,
             case_manifest_max_bytes, digits, 4096, 128, si_host_bytes, si_host_bytes,
             si_host_bytes, 1ULL << 46U, si_host_path_bytes},
            {case_manifest_max_number_bytes, 1, 1, 4, 4, 8192, 32768,
             structure::ExactEstimateAdmission{si_host_bytes},
             structure::ExactTimingMode::Disabled},
            stop};
}
} // namespace uvlas::app
