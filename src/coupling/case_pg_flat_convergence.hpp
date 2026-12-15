#pragma once

#include "case_pg_flat_newton_policy.hpp"
#include "structure/pg_flat_correction.hpp"
#include "structure/pg_flat_reduction.hpp"

namespace uvlas::coupling::detail {

enum class CasePgFlatObservationKind : std::uint8_t { Displacement, Reaction, Position };

[[nodiscard]] CasePgFlatObservationKind flat_point_kind(const io::schema::ObservationPoint& point);

struct CasePgFlatObservationLimit {
    core::ObservationId id{0};
    CasePgFlatObservationKind kind{};
    std::array<structure::ExactRational, 6> tolerance;      ///< Newton stopping allowance.
    std::array<structure::ExactRational, 6> case_tolerance; ///< Full FD-09 allowance in SI.
    [[nodiscard]] std::size_t components() const noexcept {
        return kind == CasePgFlatObservationKind::Reaction ? 6 : 3;
    }
};

struct CasePgFlatConvergenceObservation {
    core::ObservationId id{0};
    /// World XYZ position or displacement, or force XYZ then moment XYZ about the declared origin.
    std::span<const structure::PgMaterialEnclosure> values;
};

struct CasePgFlatConvergenceSamples {
    io::SchemaIdentity source;
    structure::PgSparseChartIdentity chart;
    core::TrialId trial;
    std::span<const CasePgFlatConvergenceObservation> observations;
};

struct CasePgFlatConvergenceReport {
    bool force, correction, observations, constraints;
    bool exact_zero_correction;
    std::optional<core::ObservationId> first_failed_observation;
    structure::ExactRational scaled_force_upper, scaled_correction;
    [[nodiscard]] bool converged() const noexcept {
        return force && correction && observations && constraints;
    }
};

/// Owns the fixed-time physical stopping tolerances prepared from FD-09.
class CasePgFlatConvergence {
public:
    CasePgFlatConvergence(CasePgFlatConvergence&&) noexcept = default;
    CasePgFlatConvergence& operator=(CasePgFlatConvergence&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatConvergence>
    prepare(const io::SiCase&, const CasePgFlatNewtonPolicy&, const structure::PgReferenceLimits&,
            core::ResourcePlan&) noexcept;

    [[nodiscard]] std::span<const CasePgFlatObservationLimit> observation_limits() const& noexcept {
        const auto stored = limits_.values();
        return stored.size() < count_ ? std::span<const CasePgFlatObservationLimit>{}
                                      : stored.first(count_);
    }
    [[nodiscard]] std::span<const CasePgFlatObservationLimit> observation_limits() const&& = delete;

    /// The runner supplies a fixed nonnegative lower bound on its declared
    /// dimensionless relative-force reference. This routine never infers its source.
    /// Previous is absent only for the reference seed. All current observations
    /// must nevertheless have been physically evaluated, and exact zero correction
    /// is required before assigning that seed an observation change of zero.
    [[nodiscard]] core::Result<CasePgFlatConvergenceReport>
    evaluate(const CasePgFlatNewtonPolicy&, const structure::PgSparseChart&,
             structure::PgSparseChartInput placement, const structure::detail::PgFlatReducedSystem&,
             const structure::ExactRational& fixed_scaled_force_reference_lower,
             const structure::detail::PgFlatNewtonCorrection&,
             const CasePgFlatConvergenceSamples& current,
             const CasePgFlatConvergenceSamples* previous,
             const structure::PgReferenceLimits& arithmetic,
             const structure::PgReferenceLimits& constraint_call, core::Workspace&,
             core::ResourcePlan&) const noexcept;

private:
    CasePgFlatConvergence(io::SchemaIdentity source, structure::PgSparseChartIdentity chart,
                          core::PlannedBuffer<CasePgFlatObservationLimit>&& limits,
                          std::size_t count) noexcept
        : source_(source), chart_(chart), limits_(std::move(limits)), count_(count) {}

    io::SchemaIdentity source_;
    structure::PgSparseChartIdentity chart_;
    core::PlannedBuffer<CasePgFlatObservationLimit> limits_;
    std::size_t count_;
};

} // namespace uvlas::coupling::detail
