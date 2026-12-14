#pragma once

#include <uvlas/io/si_case.hpp>

namespace uvlas::io::detail {
/// RFC 6901 spelling of a logical quantity in the owned source. No terminator.
/// Invalid rows and insufficient byte budgets fail before charging the caller.
[[nodiscard]] core::Result<core::PlannedBuffer<char>>
si_catalog_path(const SiCatalog&, std::uint64_t row, std::uint64_t max_bytes, core::ResourcePlan&,
                const std::stop_token& = {}) noexcept;
/// Canonical SI inventory for the owned source. Both output passes share one work budget.
[[nodiscard]] core::Result<core::PlannedBuffer<char>>
write_si_catalog(const SiCatalog&, std::uint64_t max_bytes, std::uint64_t max_work,
                 core::ResourcePlan&, const std::stop_token& = {}) noexcept;
} // namespace uvlas::io::detail
