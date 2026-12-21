#pragma once

#include "aero/p1_interval.hpp"

#include <span>

namespace uvlas::aero::detail::p1 {
struct Node {
    Interval coordinate, weight;
};
using Components = std::array<P1Enclosure, 3>;
double compare_rules(const Components& fine, const Components& coarse, const Interval& scale,
                     std::stop_token stop);
std::span<const Node, 8> gauss8();
std::span<const Node, 12> gauss12();
} // namespace uvlas::aero::detail::p1
