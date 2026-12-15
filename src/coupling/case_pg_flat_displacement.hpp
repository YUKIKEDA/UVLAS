#pragma once

#include "case_pg_chart.hpp"

#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::coupling::detail {

struct CasePgFlatDisplacementSample {
    core::ObservationId id;
    structure::PgShellCartesianEnclosure displacement_metres;
    structure::PgReferenceCallInfo work;
};

/// An FD-09 displacement at the configured material point of one flat Case.
class CasePgFlatDisplacement {
public:
    CasePgFlatDisplacement(CasePgFlatDisplacement&&) noexcept = default;
    CasePgFlatDisplacement& operator=(CasePgFlatDisplacement&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatDisplacement>
    prepare(const io::SiCase&, const CasePgChart&, core::ObservationId,
            const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

    /// Use the accepted position triples in the original chart layout.
    /// Recover all three components in the declared basis against the exact reference point.
    [[nodiscard]] core::Result<CasePgFlatDisplacementSample>
    recover(const CasePgChart&, structure::PgSparseChartInput accepted,
            const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    /// Apply the prepared physical observation to homogeneous original coefficients.
    [[nodiscard]] core::Result<CasePgFlatDisplacementSample>
    recover_direction(const CasePgChart&, structure::PgSparseChartInput direction,
                      const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

private:
    friend class CasePgFlatPosition;
    [[nodiscard]] static core::Result<CasePgFlatDisplacement>
    prepare_row_for(const io::SiCase&, const CasePgChart&, core::ObservationId,
                    const structure::PgReferenceLimits&, core::ResourcePlan&,
                    bool position) noexcept;
    [[nodiscard]] core::Result<CasePgFlatDisplacementSample>
    evaluate(const CasePgChart&, structure::PgSparseChartInput, bool subtract_reference,
             const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

    CasePgFlatDisplacement(
        io::SchemaIdentity source, structure::PgSparseChartIdentity chart, core::ObservationId id,
        structure::PgConstraintPatchLayout columns, core::Index original_columns,
        core::PlannedBuffer<structure::ExactRational>&& row,
        structure::PgCartesianExactPosition&& reference,
        core::PlannedBuffer<std::array<structure::ExactRational, 9>>&& axes) noexcept
        : source_(source),
          chart_(chart),
          id_(id),
          columns_(columns),
          original_columns_(original_columns),
          row_(std::move(row)),
          reference_(std::move(reference)),
          axes_(std::move(axes)) {}

    io::SchemaIdentity source_;
    structure::PgSparseChartIdentity chart_;
    core::ObservationId id_;
    structure::PgConstraintPatchLayout columns_;
    core::Index original_columns_;
    core::PlannedBuffer<structure::ExactRational> row_;
    structure::PgCartesianExactPosition reference_;
    core::PlannedBuffer<std::array<structure::ExactRational, 9>> axes_;
};

/// A position uses the same material row, but retains the reference offset.
/// Keep it distinct from the displacement observer used for mode recovery.
class CasePgFlatPosition {
public:
    [[nodiscard]] static core::Result<CasePgFlatPosition>
    prepare(const io::SiCase&, const CasePgChart&, core::ObservationId,
            const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;
    [[nodiscard]] core::ObservationId id() const noexcept {
        return row_.id_;
    }
    [[nodiscard]] core::Result<structure::PgShellCartesianEnclosure>
    recover(const CasePgChart&, structure::PgSparseChartInput accepted,
            const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

private:
    explicit CasePgFlatPosition(CasePgFlatDisplacement&& row) noexcept : row_(std::move(row)) {}
    CasePgFlatDisplacement row_;
};

} // namespace uvlas::coupling::detail
