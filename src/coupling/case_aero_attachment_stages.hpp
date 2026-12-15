#pragma once

#include "aero/p1_interval_private.hpp"
#include "case_aero_attachment.hpp"

namespace uvlas::coupling::detail::aero_attachment_detail {

struct Row {
    aero::detail::ResolvedQuery point;
    RoundedFacetTangents surface;
    NonpenetrationVector velocity;
    PrescribedAeroRow source;
};

/// Internal staging only. The view members borrow the stage request, which
/// remains in scope until positions and rows have been bound to one contact.
struct Sample {
    CaseMotionEvaluation motion;
    std::span<const aero::detail::PointId> moving;
    std::span<const PrescribedAeroRow> rows;
};

[[nodiscard]] core::Result<Sample>
sample(const PrescribedAeroAttachment&, const PrescribedAeroAttachment&,
       const PrescribedAeroReference&, CaseMotionTimeQuery, const PrescribedAeroProjection&,
       aero::detail::pchip::CurveWorkspace&, aero::detail::GeometryWorkspace&,
       const PrescribedAeroSamplingLimits&, core::ResourcePlan&, aero::detail::p1::Work&,
       core::FailureDetails = {}) noexcept;

[[nodiscard]] core::Result<core::PlannedBuffer<std::optional<Row>>>
bind_rows(const Sample&, const aero::detail::GlobalContactState&, const PrescribedAeroProjection&,
          aero::detail::GeometryWorkspace&, const PrescribedAeroSamplingLimits&,
          core::ResourcePlan&, aero::detail::p1::Work&) noexcept;

[[nodiscard]] aero::detail::ScalarWords centre(const io::SiEnclosure&);

} // namespace uvlas::coupling::detail::aero_attachment_detail
