#pragma once
#include <uvlas/io/si_case.hpp>

namespace uvlas::io::detail {
struct SiDocumentDiagnostic {
    std::optional<std::uint64_t> row;
    std::string_view field;
    std::optional<std::size_t> byte;
    core::PlannedBuffer<char> pointer;
};

[[nodiscard]] core::Result<SiCase>
convert_using_si_document(const SchemaCase& source, std::span<const std::byte>, const SiCatalog&,
                          const InputLimits&, const SiLimits&, core::ResourcePlan&,
                          SiDocumentDiagnostic&, SiDiagnostic&) noexcept;
} // namespace uvlas::io::detail
