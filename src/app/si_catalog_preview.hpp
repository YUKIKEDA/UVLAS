#pragma once

#include "cli_read_control.hpp"
#include "si_host_limits.hpp"

namespace uvlas::app {
/// Use the already owned source, including the exact spelling of its bytes.
[[nodiscard]] core::Result<core::PlannedBuffer<char>>
si_catalog_preview(const ValidatedCase&, std::uint64_t maximum_bytes = si_host_output_bytes,
                   const std::stop_token& = {}) noexcept;
int print_si_catalog(const std::filesystem::path&,
                     std::uint64_t maximum_bytes = si_host_output_bytes,
                     const CliReadControl& = {});
} // namespace uvlas::app
