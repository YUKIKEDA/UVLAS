#pragma once
#include "coupled/transient_j1.hpp"

namespace uvlas::coupled::j1::step_detail {
// The bound variation is evaluated on the predecessor's chart, not the
// endpoint chart. The spans are borrowed only during a residual action.
struct MappedHistory {
    structure::shell::PlateStencil plate;
    aero::detail::HistoryVariation flow;
    std::span<const aero::detail::InitialRate> initial;
};
numeric::Result<TransientAction> evaluate(const TransientModel&, const TransientInput&,
                                          const TransientDirection&, const MappedHistory*,
                                          const TransientLimits&, const std::stop_token&,
                                          std::optional<aero::detail::FixedAge> = {}) noexcept;
} // namespace uvlas::coupled::j1::step_detail
