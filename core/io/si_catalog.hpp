#pragma once
#include "io/schema.hpp"

#include <string>

namespace uvlas::io {
struct SiCatalogLimits {
    // Pointer lengths are measured before JSON escaping. output_bytes
    // covers the entire UTF-8 payload, without a terminator or newline.
    std::uint64_t rows, pointer_bytes, total_path_bytes, output_bytes;
};
[[nodiscard]] numeric::Result<std::string> si_catalog(const FieldCatalog&, SiCatalogLimits,
                                                      const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
