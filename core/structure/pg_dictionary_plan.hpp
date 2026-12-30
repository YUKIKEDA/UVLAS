#pragma once

#include "numeric/failure.hpp"
#include "structure/pg_coefficients.hpp"

namespace uvlas::structure {
struct PgDictionaryPlan {
    std::uint64_t columns, payload_bytes;
};
// Before rank selection, every selected column must come from this dictionary.
[[nodiscard]] numeric::Result<PgDictionaryPlan>
plan_dictionary(unsigned n, std::size_t height_terms, PgLimits) noexcept;
} // namespace uvlas::structure
