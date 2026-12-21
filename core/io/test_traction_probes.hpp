#pragma once
#include "io/traction_plate.hpp"
namespace uvlas::io::traction_test {
void axial_mode(const TractionPlate&, const structure::shell::PlateAction&,
                structure::PgTraceLimits);
void probes(const TractionPlate&, const structure::shell::PlateAction&, structure::PgTraceLimits);
} // namespace uvlas::io::traction_test
