#pragma once
#include "si_requirements_document.hpp"
#include "validate_case.hpp"

namespace uvlas::app {
/// Bind one explicitly selected requirements file to the acquired Case. Never
/// reacquire the Case or resolve this host path relative to the Case directory.
[[nodiscard]] core::Result<io::SiCase>
convert_case_with_requirements(const ValidatedCase&, const std::filesystem::path&,
                               core::ResourcePlan&, const std::stop_token&,
                               io::detail::SiDocumentDiagnostic&, io::SiDiagnostic&) noexcept;
} // namespace uvlas::app
