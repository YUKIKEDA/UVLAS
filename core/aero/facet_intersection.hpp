#pragma once

#include "aero/contact.hpp"

namespace uvlas::aero::detail {
using Corners = std::array<const Position*, 3>;
bool degenerate(const Corners& x);

struct PairResult {
    Shared allowed;
    bool valid;
};
PairResult check_pair(const Facet& a, const Corners& x, const Facet& b, const Corners& y);
} // namespace uvlas::aero::detail
