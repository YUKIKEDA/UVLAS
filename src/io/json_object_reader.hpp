#pragma once

#include <stop_token>
#include <uvlas/io/input_document.hpp>

namespace uvlas::io::detail {

/// Apply the Case envelope checks while using the caller's acquisition stop token.
[[nodiscard]] core::Result<InputDocument> read_case_json_document(std::span<const std::byte>,
                                                                  SourceId, const InputLimits&,
                                                                  core::ResourcePlan&,
                                                                  std::optional<InputDiagnostic>&,
                                                                  const std::stop_token&) noexcept;

/// Read a strict JSON object with the existing source and parser quotas. The caller
/// validates the document-specific envelope before passing it to any consumer.
/// Cancellation returns Cancelled without a syntax diagnostic.
[[nodiscard]] core::Result<InputDocument> read_json_object(std::span<const std::byte>, SourceId,
                                                           const InputLimits&, core::ResourcePlan&,
                                                           std::optional<InputDiagnostic>&,
                                                           const std::stop_token& = {}) noexcept;

} // namespace uvlas::io::detail
