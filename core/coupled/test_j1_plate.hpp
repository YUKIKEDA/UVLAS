#pragma once
#include "coupled/static_j1.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::cantilever_test;
namespace j1 = uvlas::coupled::j1;
using uvlas::aero::Position;
using uvlas::aero::detail::Admission;
using uvlas::aero::detail::P1Enclosure;
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
j1::Conditions conditions(int angle) {
    const double theta = angle * std::numbers::pi / 180.;
    return {{1, 2, 87, 4, 5},
            1,
            2,
            Q(1, 2),
            {0, -8, 0},
            xyz(0, -8 * std::cos(theta), 8 * std::sin(theta)),
            {},
            {.01, 0},
            1.25};
}
const Q width = Q(1) / (boost::multiprecision::cpp_int(1) << 80);
const j1::Limits limits{plan,
                        {500'000'000, 8192},
                        200'000'000,
                        10'000'000,
                        {width, width, width, width},
                        {1000000, 1000000},
                        {{128ULL << 20, 16ULL << 20, 2000, 10'000'000, 2'000'000, 40'000'000},
                         Admission::Estimate,
                         1e-9,
                         20.,
                         1e-6}};
double center(const P1Enclosure& x) {
    return std::ldexp(x.center.hi + x.center.lo, x.exponent);
}
} // namespace
