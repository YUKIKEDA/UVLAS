#pragma once
#include "structure/pg_stiffness_detail.hpp"

namespace uvlas::structure::shell::plate_detail {
// Each polynomial is expressed on a closed cell [-1,1]^3. The absolute
// error has the same units as its coefficients. Charge splits to the trial.
void certify_det(const std::map<Exponent, Q>&, unsigned& splits, Work&);
void certify_det(const std::map<Exponent, PlateInteger>&, const Q& error, unsigned& splits, Work&);
} // namespace uvlas::structure::shell::plate_detail
