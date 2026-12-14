#pragma once

#include "aero/p1_interval_private.hpp"
#include "case_beam_bdf2.hpp"

#include <uvlas/core/state.hpp>

namespace uvlas::coupling::detail {

using BeamMassInterval = aero::detail::p1::Interval;

struct CaseBeamMassGenerations {
    core::GeometryGeneration reference;
    core::ChartGeneration chart;
    core::PrecisionGeneration precision;
    bool operator==(const CaseBeamMassGenerations&) const = default;
};

struct CaseBeamMassLimits {
    std::uint64_t maximum_exact_section_bits;
    std::uint64_t maximum_scalar_work;
    std::stop_token cancellation;
};

struct CaseBeamVelocityPolynomial {
    std::span<const BeamMassInterval> coefficients;
    aero::detail::p1::Bound uniform_tail;
};

using CaseBeamVelocityColumns = std::array<std::array<CaseBeamVelocityPolynomial, 6>, 12>;

struct CaseBeamMaterialMotion {
    std::array<CaseBeamVelocityPolynomial, 6> velocity, body_velocity_rate;
};

/// Supplied by the qualified kinematic evaluator. Each velocity column uses
/// fixed-chart coordinates, then six body twist components (linear, angular).
/// Coefficients are ascending powers of the normalized material coordinate
/// t=s/L. The tail is a componentwise absolute bound on all of [0,1].
struct CaseBeamMassKinematics {
    CaseBeamMassKinematics(core::EvaluationTarget target_value, io::SchemaIdentity source_value,
                           std::uint64_t beam_value,
                           structure::detail::BeamSectionSymmetry symmetry_value,
                           CaseBeamMassGenerations generation_values,
                           const CaseBeamVelocityColumns& polynomial_columns) noexcept
        : target(target_value),
          case_source(source_value),
          beam(beam_value),
          symmetry(symmetry_value),
          generations(generation_values),
          columns(polynomial_columns) {}

    core::EvaluationTarget target;
    io::SchemaIdentity case_source;
    std::uint64_t beam;
    structure::detail::BeamSectionSymmetry symmetry;
    CaseBeamMassGenerations generations;
    CaseBeamVelocityColumns columns;
};

struct CaseBeamAccelerationDirection {
    std::array<BeamMassInterval, 3> world_metres_per_second_squared;
    std::array<BeamMassInterval, 3> right_chart_radians_per_second_squared;
};

struct CaseBeamMassRow {
    std::array<BeamMassInterval, 3> world_newtons;
    std::array<BeamMassInterval, 3> right_chart_newton_metres;
};

struct CaseBeamReferenceMassResult {
    CaseBeamReferenceMassResult(const io::SchemaIdentity& source_value, std::uint64_t beam_value)
        : source(source_value), beam(beam_value) {}

    io::SchemaIdentity source;
    std::uint64_t beam;
    std::array<CaseBeamMassRow, 2> ends{};
    std::uint64_t scalar_work{};
};

struct CaseBeamMassActionResult {
    core::EvaluationTarget target;
    std::array<CaseBeamMassRow, 2> ends;
    std::uint64_t scalar_work{};
};

/// Exact resolved beam placement supplied by the trial payload owner.
struct CaseBeamCurrentPlacement {
    core::EvaluationTarget target;
    io::SchemaIdentity source;
    std::uint64_t beam;
    structure::detail::BeamSectionSymmetry symmetry;
    CaseBeamMassGenerations generations;
    std::array<CaseBeamReferenceEndpoint, 2> ends;
    std::array<structure::detail::BeamMatrix3, 2> chart_anchors;
};

/// Owns the section and the checked polynomial columns for the fixed reference
/// chart or one trial revision. The trial producer qualifies its kinematic
/// enclosures, chart and retained state before supplying its columns.
class CaseBeamMassAction {
public:
    static constexpr std::size_t maximum_coefficients = 129;

    CaseBeamMassAction(CaseBeamMassAction&&) noexcept;
    CaseBeamMassAction& operator=(CaseBeamMassAction&&) noexcept;
    CaseBeamMassAction(const CaseBeamMassAction&) = delete;
    CaseBeamMassAction& operator=(const CaseBeamMassAction&) = delete;
    ~CaseBeamMassAction();

    [[nodiscard]] static core::Result<CaseBeamMassAction>
    prepare(const CaseBeamReference&, const core::TrialState&, CaseBeamMassGenerations,
            const CaseBeamMassKinematics&, const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

    /// Prepare columns directly from the Case reference, without a trial state.
    [[nodiscard]] static core::Result<CaseBeamMassAction>
    prepare_reference(const CaseBeamReference&, const structure::detail::BeamLogPrecision&,
                      const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                      core::ResourcePlan&) noexcept;

    [[nodiscard]] core::Result<CaseBeamReferenceMassResult>
    apply_reference(const std::array<CaseBeamAccelerationDirection, 2>&, const CaseBeamMassLimits&,
                    core::ResourcePlan&) const noexcept;

    [[nodiscard]] core::Result<CaseBeamMassActionResult>
    apply(const core::TrialState&, CaseBeamMassGenerations,
          const std::array<CaseBeamAccelerationDirection, 2>&, const CaseBeamMassLimits&,
          core::ResourcePlan&) const noexcept;

    /// Linear acceleration contribution in the original finite chart:
    /// pull back M with the current SO(3) chart and use physical D_h v.
    [[nodiscard]] static core::Result<CaseBeamMassActionResult>
    evaluate_physical_bdf2(const CaseBeamReference&, const CaseBeamCurrentPlacement&,
                           CaseBeamMassGenerations, const case_clock_detail::Grid&,
                           const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
                           std::span<const CaseBeamAcceptedWorldVelocity>,
                           const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
                           const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                           core::ResourcePlan&) noexcept;

    /// Full current inertia. Includes the convective material acceleration
    /// and spatial momentum transport from the same physical trial velocity.
    [[nodiscard]] static core::Result<CaseBeamMassActionResult> evaluate_physical_bdf2_inertia(
        const CaseBeamReference&, const CaseBeamCurrentPlacement&, CaseBeamMassGenerations,
        const case_clock_detail::Grid&, const core::TrialState&,
        const CaseBeamProjectedWorldVelocity&, std::span<const CaseBeamAcceptedWorldVelocity>,
        const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
        const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
        core::ResourcePlan&) noexcept;

private:
    struct Data;
    [[nodiscard]] static core::Result<CaseBeamMassActionResult>
    evaluate_current(const CaseBeamReference&, const CaseBeamCurrentPlacement&,
                     CaseBeamMassGenerations, const case_clock_detail::Grid&,
                     const core::TrialState&, const CaseBeamProjectedWorldVelocity&,
                     std::span<const CaseBeamAcceptedWorldVelocity>, const CaseFlowClockLimits&,
                     const structure::detail::BeamLogPrecision&,
                     const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                     core::ResourcePlan&, bool include_velocity) noexcept;
    [[nodiscard]] static core::Result<CaseBeamMassAction>
    prepare_columns(const CaseBeamReferenceData&, const CaseBeamVelocityColumns&,
                    const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;
    [[nodiscard]] core::Result<CaseBeamReferenceMassResult>
    apply_columns(const std::array<CaseBeamAccelerationDirection, 2>&, const CaseBeamMassLimits&,
                  core::ResourcePlan&, const CaseBeamMaterialMotion* = nullptr) const noexcept;
    explicit CaseBeamMassAction(core::PlannedBuffer<Data>&&) noexcept;
    core::PlannedBuffer<Data> data_;
};

} // namespace uvlas::coupling::detail
