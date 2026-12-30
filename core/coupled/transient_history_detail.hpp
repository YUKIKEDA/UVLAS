#pragma once
#include "coupled/transient_j1.hpp"

namespace uvlas::coupled::j1::step_detail {
// Only the outward binary64 projection of a search residual can be
// deferred, and only if this row already forces another GMRES iteration.
[[nodiscard]] double search_residual(const structure::Rational& center,
                                     const structure::Rational& radius, double scale,
                                     double linear_fraction);
// The bound variation is evaluated on the predecessor's chart, not the
// endpoint chart. The spans are borrowed only during a residual action.
struct MappedHistory {
    structure::shell::PlateStencil plate;
    aero::detail::HistoryVariation flow;
    std::span<const aero::detail::InitialRate> initial;
};
} // namespace uvlas::coupled::j1::step_detail
