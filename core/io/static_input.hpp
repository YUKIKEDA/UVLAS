#pragma once
#include "io/prepare_static_plate.hpp"
#include "io/static_numerics.hpp"

#include <chrono>

namespace uvlas::io {
struct StaticInputLimits {
    SourceId case_id, si_id;
    InputLimits case_document, si_document;
    CatalogLimits catalog;
    // Exact limits and action cap also apply to the separate numerics pass.
    StaticPlateLimits plate;
    PlatePreparationLimits preparation;
    // Cumulative document, catalog, SI and policy storage. The PG stages
    // have separate work and storage limits in preparation.
    std::uint64_t document_bytes;
};
class StaticInput {
    FieldCatalog catalog_;
    PreparedStaticPlate plate_;
    StaticNumerics numerics_;
    std::chrono::steady_clock::time_point validated_at_;
    StaticInput(FieldCatalog&&, PreparedStaticPlate&&, StaticNumerics&&,
                std::chrono::steady_clock::time_point) noexcept;
    friend numeric::Result<StaticInput> prepare_static_input(std::span<const std::byte>,
                                                             std::span<const std::byte>,
                                                             const StaticInputLimits&,
                                                             const std::stop_token&) noexcept;

public:
    StaticInput(StaticInput&&) noexcept = default;
    StaticInput& operator=(StaticInput&&) noexcept = default;
    [[nodiscard]] const FieldCatalog& catalog() const& noexcept {
        return catalog_;
    }
    const FieldCatalog& catalog() const&& = delete;
    [[nodiscard]] const PreparedStaticPlate& plate() const& noexcept {
        return plate_;
    }
    const PreparedStaticPlate& plate() const&& = delete;
    [[nodiscard]] const StaticNumerics& numerics() const& noexcept {
        return numerics_;
    }
    const StaticNumerics& numerics() const&& = delete;
    // After structural validation, before SI matching and PG preparation.
    [[nodiscard]] std::chrono::steady_clock::time_point validated_at() const noexcept {
        return validated_at_;
    }
};
// Two complete byte sequences, no filesystem root. A Case declaring
// external references needs the reference-aware path instead.
[[nodiscard]] numeric::Result<StaticInput>
prepare_static_input(std::span<const std::byte> case_bytes, std::span<const std::byte> si_bytes,
                     const StaticInputLimits&, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
