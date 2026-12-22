#pragma once
#include "structure/pg_laminate.hpp"
namespace uvlas::structure::shell::detail {
// Called after reference regularity has been checked on every volume.
void certify_orientation(const PgTransform&, const Rational& length, const PgPartitionData&,
                         std::span<const Vec>, OrientationLimits, const std::stop_token&);
} // namespace uvlas::structure::shell::detail
