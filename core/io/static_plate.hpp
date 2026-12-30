#pragma once
#include "coupled/static_j1.hpp"
#include "io/schema.hpp"

namespace uvlas::io {
struct StaticPlateLimits {
    SiMapLimits match;
    QuantityLimits each;
    std::uint64_t actions;
};
struct StaticPlateIssue {
    std::optional<std::int64_t> node;
    std::optional<SiMapIssue> requirements;
};
struct InitialInterval {
    Rational step, end;
    std::uint64_t maximum_steps{};
    bool physical{};
};
// A physical time window, not a row-capacity policy. The distance and
// error targets remain to be assessed against the actual equilibrium.
struct FlutterWindow {
    Rational step, duration, distance, error_budget;
    unsigned intervals;
};
struct PlateFields {
    InputDocument::Identity source, requirements;
    std::uint64_t shell, geometry, support, layer, material, branch, surface, root_boundary;
    structure::PgGraph graph;
    structure::PgFrame frame;
    structure::PgMesh mesh;
    std::array<structure::PgPoint, 4> domain;
    Rational young, poisson, density;
    structure::shell::Isotropic law; // Checked projection used by PlateTrial.
    unsigned chordwise, spanwise;
    std::uint64_t wake_capacity;
    bool free_transport{};
    std::optional<FlutterWindow> window;
    Rational speed, fluid_density, core_radius;
    structure::PgTriple wind, transport, moment_origin;
    Rational reference_density, reference_speed, area, chord, span;
    std::vector<ConvertedQuantity> quantities;
    // L1 enclosure of normalization and two-word projection at the requested speed.
    std::optional<Rational> projected_wind_gap{};
};
namespace plate_detail {
class Reader;
}
/// Static physics fields for a clamped rectangular PG patch. This is not
/// approval of numerical policies, error budgets or the converged branch.
class StaticPlate {
    friend class plate_detail::Reader;
    friend class static_detail::Preparation;
    StaticPlate() = default;
    PlateFields fields_{};
    aero::Position wind_{}, origin_{};
    numeric::WordPair core_{};
    double density_{};

public:
    StaticPlate(StaticPlate&&) noexcept = default;
    StaticPlate& operator=(StaticPlate&&) noexcept = default;
    [[nodiscard]] const PlateFields& data() const& noexcept {
        return fields_;
    }
    const PlateFields& data() const&& = delete;
    // The steady age increment is explicitly supplied, never inferred from
    // the row capacity or from a physical retention window.
    [[nodiscard]] numeric::Result<coupled::j1::Conditions>
    conditions(coupled::transfer::Key key, const Rational& age_step,
               unsigned intervals = 1) const noexcept;
};
[[nodiscard]] numeric::Result<StaticPlate>
read_static_plate(const FieldCatalog&, const InputDocument& requirements, StaticPlateLimits,
                  DocumentBudget&, std::stop_token, std::optional<StaticPlateIssue>&,
                  InitialInterval* transient = nullptr,
                  std::optional<std::uint64_t> flutter_branch = {}) noexcept;
} // namespace uvlas::io
