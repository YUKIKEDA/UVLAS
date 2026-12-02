#pragma once

#include "case_pg_flat_convergence.hpp"
#include "case_pg_flat_displacement.hpp"
#include "case_pg_flat_trial.hpp"

#include <memory>
#include <uvlas/numerics/eigen_generalized.hpp>
#include <uvlas/structure/pg_rigid_support_rows.hpp>
#include <variant>

namespace uvlas::coupling::detail {

struct CasePgFlatEquilibriumLimits {
    CasePgFlatTrialLimits trial;
    structure::PgRigidSupportLimits reaction;
    structure::detail::PgFlatReductionLimits reduction;
    std::uint64_t maximum_original_stiffness_entries{};
};

struct CasePgFlatEquilibriumLinear {
    CasePgFlatEquilibriumLinear(
        numerics::linear::Context identity, core::RhsGeneration rhs,
        core::NumericalGeneration rhs_buffer, core::NumericalGeneration correction,
        core::ObservationId residual_observation, core::ObservationId backward_observation,
        const numerics::linear::ConsumerEvaluator<double>& consumer) noexcept
        : seed(identity),
          first_rhs(rhs),
          first_rhs_buffer(rhs_buffer),
          first_correction(correction),
          residual(residual_observation),
          backward_error(backward_observation),
          evaluator(consumer) {}

    numerics::linear::Context seed;
    core::RhsGeneration first_rhs;
    core::NumericalGeneration first_rhs_buffer, first_correction;
    core::ObservationId residual, backward_error;
    const numerics::linear::ConsumerEvaluator<double>& evaluator;
};

struct CasePgFlatEquilibriumObservation {
    core::ObservationId id{0};
    CasePgFlatObservationKind kind{};
    std::array<structure::PgMaterialEnclosure, 6> values;
};

struct CasePgFlatEquilibriumIdentity {
    io::SchemaIdentity source;
    structure::PgSparseChartIdentity chart;
    numerics::linear::Context context;

    /// Match the same published result and its original numerical context.
    [[nodiscard]] bool same_result(const CasePgFlatEquilibriumIdentity&) const noexcept;

private:
    friend class CasePgFlatEquilibriumPublisher;
    using Owner = std::shared_ptr<const core::PlannedBuffer<std::byte>>;
    CasePgFlatEquilibriumIdentity(const io::SchemaIdentity& source_identity,
                                  const structure::PgSparseChartIdentity& chart_identity,
                                  const numerics::linear::Context& numerical_context,
                                  Owner&& result_owner) noexcept
        : source(source_identity),
          chart(chart_identity),
          context(numerical_context),
          owner_(std::move(result_owner)) {}

    // Copies keep the token alive so a destroyed result's address cannot be reused.
    Owner owner_;
};

struct CasePgFlatEquilibriumMassAction {
    CasePgFlatEquilibriumIdentity identity;
    structure::ExactRational total_mass_kg;
    core::PlannedBuffer<structure::PgCartesianExactPosition> reduced_kg_metres;
};

/// The reduced Cartesian matrix is M_scalar tensor I_3 in coefficient-major order.
struct CasePgFlatReducedMass {
    CasePgFlatEquilibriumIdentity identity;
    structure::ExactRational total_mass_kg;
    core::Index scalar_order;
    core::PlannedBuffer<structure::ExactRational>
        upper_kg; ///< Packed by column, diagonal included.
};

struct CasePgFlatEigenResidualScales {
    std::span<const structure::PgCartesianExactPosition> coordinates_metres;
    const structure::ExactRational& mass_kg_metres_squared;
    const structure::ExactRational& eigenvalue_per_second_squared;
};

struct CasePgFlatMassGramErrors {
    structure::ExactRational normalization;
    structure::ExactRational orthogonality;
};

/// The physical matrix is bounded by the center and an absolute error row sum.
struct CasePgModalMatrixEnclosure {
    numerics::PrecisionBuffer<double> center;
    core::PlannedBuffer<double> absolute_error_row_sums;
};

/// Owned full algebraic spectrum from the symmetric TwoWord path.
struct CasePgFlatTwoWordSpectrum {
    numerics::PrecisionBuffer<double> eigenvalues;
    numerics::PrecisionBuffer<double> basis;
    CasePgModalMatrixEnclosure stiffness;
    CasePgModalMatrixEnclosure mass;
    numerics::linear::Context mass_context;
    core::PlannedBuffer<double> component_scales;
    double eigenvalue_scale;
    double mass_scale;
    numerics::eigen::GeneralizedMetricRequest accuracy;
    numerics::eigen::GeneralizedLimits limits;
    numerics::eigen::StateDiagnosticContext state;
    numerics::eigen::AttemptDiagnostics diagnostics;
    numerics::eigen::GeneralizedPhysicalCoverageUnresolved physical_coverage;
    double mass_qualification_shift;
    numerics::linear::BackendAdmission backend_admission;
};

/// Full algebraic spectrum with bounds against the accepted trial's original K/M.
class CasePgFlatEigenSpectrum {
public:
    CasePgFlatEigenSpectrum(CasePgFlatEigenSpectrum&&) noexcept = default;
    CasePgFlatEigenSpectrum& operator=(CasePgFlatEigenSpectrum&&) noexcept = default;

    [[nodiscard]] const CasePgFlatEquilibriumIdentity& identity() const& noexcept {
        return identity_;
    }
    [[nodiscard]] const CasePgFlatEquilibriumIdentity& identity() const&& = delete;
    using Packet = std::variant<numerics::eigen::GeneralizedSpectrum, CasePgFlatTwoWordSpectrum>;
    [[nodiscard]] const Packet& packet() const& noexcept {
        return packet_;
    }
    [[nodiscard]] const Packet& packet() const&& = delete;
    [[nodiscard]] std::size_t eigenvalue_count() const noexcept;
    [[nodiscard]] core::Result<numerics::TwoWordValue> eigenvalue(std::size_t) const noexcept;
    [[nodiscard]] const structure::ExactRational& original_residual() const& noexcept {
        return original_residual_;
    }
    [[nodiscard]] const structure::ExactRational& original_residual() const&& = delete;
    [[nodiscard]] const CasePgFlatMassGramErrors& original_mass_gram() const& noexcept {
        return original_mass_gram_;
    }
    [[nodiscard]] const CasePgFlatMassGramErrors& original_mass_gram() const&& = delete;

    [[nodiscard]] const CasePgFlatReducedMass& original_mass() const& noexcept {
        return original_mass_;
    }
    [[nodiscard]] const CasePgFlatReducedMass& original_mass() const&& = delete;

    /// Evaluate the stored, mass-normalized column at a Case material displacement point.
    /// The zero-based column is an algebraic ordinal. Selection of physical modes is separate.
    [[nodiscard]] core::Result<CasePgFlatDisplacementSample>
    recover_mode_displacement(const CasePgFlatEquilibriumIdentity&, const CasePgChart&,
                              const CasePgFlatDisplacement&, std::size_t column,
                              const structure::PgReferenceLimits& chart_limits,
                              const structure::PgReferenceLimits& observation_limits,
                              core::Workspace&, core::ResourcePlan&) const noexcept;

private:
    friend class CasePgFlatEquilibriumAccepted;
    CasePgFlatEigenSpectrum(CasePgFlatEquilibriumIdentity identity, Packet&& packet,
                            structure::ExactRational&& original_residual,
                            CasePgFlatMassGramErrors&& original_mass_gram,
                            CasePgFlatReducedMass&& original_mass) noexcept
        : identity_(std::move(identity)),
          packet_(std::move(packet)),
          original_residual_(std::move(original_residual)),
          original_mass_gram_(std::move(original_mass_gram)),
          original_mass_(std::move(original_mass)) {}

    CasePgFlatEquilibriumIdentity identity_;
    Packet packet_;
    structure::ExactRational original_residual_;
    CasePgFlatMassGramErrors original_mass_gram_;
    CasePgFlatReducedMass original_mass_;
};

struct CasePgFlatObservationReference {
    structure::ExactRational value, uncertainty;
    structure::ExactRational fixed_tolerance; ///< Independent A5-01 allowance in SI.
};

struct CasePgFlatObservationComparison {
    structure::ExactRational error_upper, case_tolerance;
    bool within_case_tolerance, within_fixed_tolerance;
};

class CasePgFlatEquilibriumPublisher;

/// Owns the visit that actually met the equilibrium stopping criteria. Comparison is bound to
/// its Case, chart and evaluated model, layout, trial and generation.
class CasePgFlatEquilibriumAccepted {
public:
    CasePgFlatEquilibriumAccepted(CasePgFlatEquilibriumAccepted&&) noexcept = default;
    CasePgFlatEquilibriumAccepted& operator=(CasePgFlatEquilibriumAccepted&&) noexcept = default;
    [[nodiscard]] const CasePgFlatEquilibriumIdentity& identity() const& noexcept {
        return identity_;
    }
    [[nodiscard]] const CasePgFlatEquilibriumIdentity& identity() const&& = delete;
    [[nodiscard]] const CasePgFlatIterate& iterate() const& noexcept {
        return iterate_;
    }
    [[nodiscard]] const CasePgFlatIterate& iterate() const&& = delete;
    [[nodiscard]] std::span<const CasePgFlatEquilibriumObservation> observations() const& noexcept {
        return observations_.values();
    }
    [[nodiscard]] std::span<const CasePgFlatEquilibriumObservation> observations() const&& = delete;
    [[nodiscard]] const CasePgFlatConvergenceReport& convergence() const& noexcept {
        return convergence_;
    }
    [[nodiscard]] const CasePgFlatConvergenceReport& convergence() const&& = delete;
    [[nodiscard]] const structure::detail::PgFlatSparseTangent&
    original_stiffness() const& noexcept {
        return original_stiffness_;
    }
    [[nodiscard]] const structure::detail::PgFlatSparseTangent&
    original_stiffness() const&& = delete;
    [[nodiscard]] const structure::detail::PgFlatReducedSystem& reduced() const& noexcept {
        return reduced_;
    }
    [[nodiscard]] const structure::detail::PgFlatReducedSystem& reduced() const&& = delete;

    /// Apply J^T M J for the accepted trial using its original consistent mass.
    /// The chart and prepared elastic inputs borrowed by the solve must remain live.
    /// The chart arithmetic limits apply separately to the lift and transpose.
    [[nodiscard]] core::Result<CasePgFlatEquilibriumMassAction>
    mass_action(const CasePgFlatEquilibriumIdentity&, const CasePgChart&,
                structure::PgSparseChartInput free_direction,
                const structure::PgReferenceLimits& chart_limits,
                const structure::PgReferenceLimits& mass_limits, core::Workspace&,
                core::ResourcePlan&) const noexcept;

    /// Assemble the exact consistent mass on the accepted fixed chart. The order cap bounds
    /// the number of unit probes. Each probe uses the chart and mass work limits.
    [[nodiscard]] core::Result<CasePgFlatReducedMass>
    reduced_mass(const CasePgFlatEquilibriumIdentity&, const CasePgChart&,
                 core::Index maximum_scalar_order, std::uint64_t maximum_entries,
                 const structure::PgReferenceLimits& chart_limits,
                 const structure::PgReferenceLimits& mass_limits, core::Workspace&,
                 core::ResourcePlan&) const noexcept;

    /// Extract a full algebraic basis and require its original K/M error bounds to meet the
    /// request. The componentwise backward bound and physical coverage need separate policies.
    [[nodiscard]] core::Result<CasePgFlatEigenSpectrum>
    eigen_spectrum(const CasePgFlatEquilibriumIdentity&, const CasePgChart&,
                   core::NumericalGeneration mass_generation, std::uint64_t maximum_mass_entries,
                   const numerics::eigen::GeneralizedRequest&,
                   const structure::PgReferenceLimits& chart_limits,
                   const structure::PgReferenceLimits& mass_limits,
                   const structure::PgReferenceLimits& certification_limits, core::Workspace&,
                   core::ResourcePlan&) const noexcept;

    /// EIG-03 original generalized residual bound for the supplied physical eigenpair.
    /// The direction and eigenvalue are the actual retained values, with no extra rounding.
    /// The stiffness radius includes both original tangent enclosure and center projection.
    /// A finite bound alone does not certify a mode or its normalization.
    [[nodiscard]] core::Result<structure::ExactRational>
    eigen_residual_upper(const CasePgFlatEquilibriumIdentity&, const CasePgChart&,
                         structure::PgSparseChartInput mode_metres,
                         const structure::ExactRational& eigenvalue_per_second_squared,
                         const CasePgFlatEigenResidualScales&,
                         const structure::PgReferenceLimits& chart_limits,
                         const structure::PgReferenceLimits& mass_limits,
                         const structure::PgReferenceLimits& residual_limits, core::Workspace&,
                         core::ResourcePlan&) const noexcept;

    /// Compute the maximum diagonal error and infinity norm of Phi^T M Phi / m0 - I.
    /// The batch must be nonempty and no larger than the free scalar coordinate count.
    /// Each mode uses the supplied chart/action limits; Gram arithmetic shares one work limit.
    [[nodiscard]] core::Result<CasePgFlatMassGramErrors>
    mass_gram_errors(const CasePgFlatEquilibriumIdentity&, const CasePgChart&,
                     std::span<const structure::PgSparseChartInput> modes_metres,
                     const structure::ExactRational& mass_scale_kg_metres_squared,
                     const structure::PgReferenceLimits& chart_limits,
                     const structure::PgReferenceLimits& mass_limits,
                     const structure::PgReferenceLimits& gram_limits, core::Workspace&,
                     core::ResourcePlan&) const noexcept;

    /// Recover layer stresses from the actual accepted coordinates on the named Case shell.
    [[nodiscard]] core::Result<CasePgVolumeStress>
    recover_volume_stress(const CasePgFlatEquilibriumIdentity&, const io::SiCase&,
                          const CasePgChart&, const CasePgShellVolume&, numerics::PatchId,
                          core::LayerId, const structure::PgReferenceVolumePoint&,
                          const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// The reference adapter resolves the descriptor and independent SI tolerance against the
    /// same prepared Case. A disengaged component was not selected.
    [[nodiscard]] core::Result<std::array<std::optional<CasePgFlatObservationComparison>, 6>>
    compare_observation(const CasePgFlatEquilibriumIdentity&, core::ObservationId,
                        CasePgFlatObservationKind,
                        std::span<const std::optional<CasePgFlatObservationReference>> reference,
                        const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

private:
    friend class CasePgFlatEquilibriumPublisher;
    CasePgFlatEquilibriumAccepted(CasePgFlatEquilibriumIdentity, CasePgFlatIterate&&,
                                  core::PlannedBuffer<CasePgFlatEquilibriumObservation>&&,
                                  CasePgFlatConvergence&&, CasePgFlatConvergenceReport&&,
                                  structure::detail::PgFlatSparseTangent&&,
                                  structure::detail::PgFlatReducedSystem&&) noexcept;

    CasePgFlatEquilibriumIdentity identity_;
    CasePgFlatIterate iterate_;
    core::PlannedBuffer<CasePgFlatEquilibriumObservation> observations_;
    CasePgFlatConvergence observation_policy_;
    CasePgFlatConvergenceReport convergence_;
    structure::detail::PgFlatSparseTangent original_stiffness_;
    structure::detail::PgFlatReducedSystem reduced_;

    [[nodiscard]] core::Result<CasePgFlatEigenSpectrum>
    eigen_spectrum_two_word(CasePgFlatReducedMass, core::NumericalGeneration mass_generation,
                            const numerics::eigen::GeneralizedRequest&,
                            const structure::PgReferenceLimits&,
                            core::ResourcePlan&) const noexcept;
};

enum class CasePgFlatEquilibriumStage : std::uint8_t {
    AssembleTangent,
    ReduceSystem,
    SolveCorrection,
    RecoverObservations,
    EvaluateConvergence,
    AdvanceCandidate,
    IterationLimit
};

struct CasePgFlatEquilibriumUnconverged {
    core::Failure failure;
    CasePgFlatEquilibriumStage stage;
    core::TrialId last_trial;
    CasePgFlatIterate last_accepted;
    std::optional<CasePgFlatConvergenceReport> convergence;
};

using CasePgFlatEquilibriumOutcome =
    std::variant<CasePgFlatEquilibriumAccepted, CasePgFlatEquilibriumUnconverged>;

/// Solve the prepared flat structural Case on one fixed chart from its reference seed.
/// Keep the immutable chart and prepared elastic owners live for returned trial actions.
/// Preparation errors have no iterate. Subsequent failures retain the last admitted
/// position and original force; only the accepted alternative qualifies as equilibrium.
[[nodiscard]] core::Result<CasePgFlatEquilibriumOutcome> solve_case_pg_flat_equilibrium(
    const io::SiCase&, const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
    const structure::ExactRational& fixed_scaled_force_reference_lower,
    const CasePgFlatEquilibriumLinear&, const CasePgFlatEquilibriumLimits&, core::Workspace&,
    core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
