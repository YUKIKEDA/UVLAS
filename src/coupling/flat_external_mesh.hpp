#pragma once

#include "case_beam_chain_reference.hpp"
#include "case_pg_chart.hpp"
#include "io/reference_resolution.hpp"

namespace uvlas::coupling::detail {

[[nodiscard]] core::Result<CasePgChart>
prepare_external_flat_chart(const io::SiCase&, const io::detail::ReferencedCase&,
                            const CasePgRuleBinding&, const CasePgChartLimits&, core::Workspace&,
                            core::ResourcePlan&, const std::stop_token&) noexcept;

[[nodiscard]] core::Result<CaseBeamChainReference>
prepare_static_beam_chain(const io::SiCase&, const io::detail::ReferencedCase&,
                          const CasePgReferenceLimits&, core::Workspace&, core::ResourcePlan&,
                          const std::stop_token&) noexcept;
} // namespace uvlas::coupling::detail
