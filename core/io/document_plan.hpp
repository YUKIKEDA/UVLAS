#pragma once
#include "io/document.hpp"

namespace uvlas::io::document_detail {
[[nodiscard]] numeric::Result<ParserPlan> forecast(std::uint64_t bytes, std::uint64_t depth,
                                                   InputDiagnostic& diagnostic) noexcept;
}
