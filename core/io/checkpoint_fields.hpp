#pragma once
#include "io/schema.hpp"

namespace uvlas::io {
class StaticInput;
// Record encoders, not a recovery interface. Only the solver that owns all
// required fields can assemble a complete compatibility fingerprint.
namespace checkpoint_detail {
enum class Group : std::uint8_t {
    Model,
    Basis,
    Material,
    Constraint,
    Algorithm,
    Precision,
    Version
};
struct Record {
    std::string_view key, value; // binary value, borrowed
};
struct FrameLimits {
    std::uint64_t records, bytes;
};
/// The field table must supply unique keys in ascending ASCII order.
[[nodiscard]] numeric::Result<SourceDigest> frame_group(Group, std::uint64_t version,
                                                        std::span<const Record>, FrameLimits,
                                                        const std::stop_token& stop = {}) noexcept;

[[nodiscard]] numeric::Result<Record> analysis_kind(const FieldCatalog&) noexcept;
inline constexpr Record container_schema{"container.schema", "uvlas.checkpoint/1"};
inline constexpr std::string_view si_key = "si-requirements-v1";
struct RequirementLimits {
    // rows bounds the temporary index, bytes the exact record payload,
    // work the index operations and pointer comparisons. Exact caps apply
    // independently to each of the three rational fields in a row.
    std::uint64_t rows, bytes, work;
    ExactLimits each;
};
/// Canonical value of si-requirements-v1, excluding its outer frame.
[[nodiscard]] numeric::Result<std::string>
si_requirements(const StaticInput&, RequirementLimits, const std::stop_token& stop = {}) noexcept;
/// Used before solver-specific preparation. This encodes only the checked
/// mapping; it does not certify conversion accuracy or model readiness.
[[nodiscard]] numeric::Result<std::string>
si_requirements(const FieldCatalog&, const SiRows&, TokenLimits, RequirementLimits,
                const std::stop_token& stop = {}) noexcept;
} // namespace checkpoint_detail
} // namespace uvlas::io
