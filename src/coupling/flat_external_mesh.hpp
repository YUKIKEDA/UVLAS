#pragma once

#include "case_pg_chart.hpp"
#include "io/reference_resolution.hpp"

namespace uvlas::coupling::detail {

[[nodiscard]] core::Result<CasePgChart>
prepare_external_flat_chart(const io::SiCase&, const io::detail::ReferencedCase&,
                            const CasePgRuleBinding&, const CasePgChartLimits&, core::Workspace&,
                            core::ResourcePlan&, const std::stop_token&) noexcept;

} // namespace uvlas::coupling::detail
