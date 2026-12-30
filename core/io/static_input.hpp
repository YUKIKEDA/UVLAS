#pragma once
#include "io/initial_shell.hpp"
#include "io/prepare_static_plate.hpp"
#include "io/static_numerics.hpp"

#include <chrono>
#include <filesystem>
#include <utility>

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
    std::optional<SiRows> matched_;
    std::chrono::steady_clock::time_point validated_at_;
    StaticInput(FieldCatalog&&, PreparedStaticPlate&&, StaticNumerics&&, std::optional<SiRows>&&,
                std::chrono::steady_clock::time_point) noexcept;
    friend class static_detail::Preparation;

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
    const std::optional<SiRows>& matched() const& noexcept {
        return matched_;
    }
    const std::optional<SiRows>& matched() const&& = delete;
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
struct StaticFileLimits;
class ReferenceInput;
// A transient Case owns its equilibrium inputs and SI-converted initial fields.
// This adapter admits only the first fixed interval, without a restart.
class PrescribedInput final {
    StaticInput equilibrium_;
    InitialInterval interval_;
    InitialShellInput perturbation_;
    PrescribedInput(StaticInput&& equilibrium, InitialInterval&& interval,
                    InitialShellInput&& perturbation) noexcept
        : equilibrium_(std::move(equilibrium)),
          interval_(std::move(interval)),
          perturbation_(std::move(perturbation)) {}
    friend numeric::Result<PrescribedInput>
    prepare_prescribed_input(std::span<const std::byte>, std::span<const std::byte>,
                             const StaticInputLimits&, const std::stop_token&) noexcept;

    friend numeric::Result<PrescribedInput>
    prepare_prescribed_files(const ReferenceInput&, const std::filesystem::path&,
                             const StaticFileLimits&, const std::stop_token&) noexcept;

public:
    PrescribedInput(PrescribedInput&&) noexcept = default;
    PrescribedInput& operator=(PrescribedInput&&) noexcept = default;
    const StaticInput& equilibrium() const& noexcept {
        return equilibrium_;
    }
    const InitialInterval& interval() const& noexcept {
        return interval_;
    }
    const InitialShellInput& perturbation() const& noexcept {
        return perturbation_;
    }
    const StaticInput& equilibrium() const&& = delete;
    const InitialInterval& interval() const&& = delete;
    const InitialShellInput& perturbation() const&& = delete;
};
[[nodiscard]] numeric::Result<PrescribedInput>
prepare_prescribed_input(std::span<const std::byte> case_bytes, std::span<const std::byte> si_bytes,
                         const StaticInputLimits&, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
