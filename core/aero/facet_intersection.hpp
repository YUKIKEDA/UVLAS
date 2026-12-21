#pragma once

#include "aero/contact.hpp"

namespace uvlas::aero::detail {
using Corners = std::array<const Position*, 3>;
bool degenerate(const Corners& x);
// Contact of the exact average of two points with a closed triangle.
enum class Hit { None, Interior, Edge0, Edge1, Edge2, Vertex };
Hit locate_average(const Corners&, const Position&, const Position&);

struct PairResult {
    Shared allowed;
    bool valid;
};
PairResult check_pair(const Facet& a, const Corners& x, const Facet& b, const Corners& y);
} // namespace uvlas::aero::detail
