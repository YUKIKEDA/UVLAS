#pragma once
#include "numeric/eigenpair.hpp"

namespace uvlas::numeric::pair_detail {
// Internal checkpoint validation. Throws on malformed phase or norm.
void verify_normalization(const PairCheck&, std::uint64_t bits, const std::stop_token&);
} // namespace uvlas::numeric::pair_detail
