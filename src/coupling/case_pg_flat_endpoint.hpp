#pragma once

#include "case_pg_flat_momentum.hpp"
#include "pg_aero_attachment.hpp"

namespace uvlas::coupling::detail {

struct PgFlatEndpointLimits {
    PgFlatMomentumLimits momentum;
    structure::PgReferenceLimits projection, chart_call;
    double metres{}, metres_per_second{};
};

/// One fixed shell. Evaluate the structural equations and generate the nominal
/// and tangent coefficients for the aerodynamic trial from the same step.
class PgFlatEndpoint {
public:
    [[nodiscard]] static core::Result<PgFlatEndpoint>
    prepare(const CasePgChart&, const CasePgFlatTrialPatch&, const PgFlatBdf2Step&,
            const aero::detail::GeometryContext&, aero::detail::P1ActionStamp, core::Precision,
            const PgFlatEndpointLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    /// Return views into this owner only after checking the whole candidate.
    [[nodiscard]] core::Result<PgAeroState> trial(const PgAeroState&) const& noexcept;
    [[nodiscard]] core::Result<PgAeroState> direction(const PgAeroState&) const& noexcept;
    [[nodiscard]] core::Result<PgAeroState> trial(const PgAeroState&) const&& = delete;
    [[nodiscard]] core::Result<PgAeroState> direction(const PgAeroState&) const&& = delete;
    [[nodiscard]] PgFlatMomentum release_momentum() && noexcept {
        return std::move(momentum_);
    }

private:
    struct Field {
        core::PlannedBuffer<double> high, low;
    };
    PgFlatEndpoint(PgFlatMomentum&& momentum, const aero::detail::GeometryContext& context,
                   aero::detail::P1ActionStamp stamp, core::Precision format) noexcept
        : momentum_(std::move(momentum)), context_(context), stamp_(stamp), format_(format) {}
    [[nodiscard]] core::Result<PgAeroState> checked(const PgAeroState&, const Field&,
                                                    const Field&) const noexcept;

    PgFlatMomentum momentum_;
    aero::detail::GeometryContext context_;
    aero::detail::P1ActionStamp stamp_;
    core::Precision format_;
    Field position_, velocity_, delta_position_, delta_velocity_;
};

} // namespace uvlas::coupling::detail
