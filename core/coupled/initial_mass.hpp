#pragma once
#include "coupled/startup.hpp"
#include "structure/pg_dynamics.hpp"

namespace uvlas::coupled::j1::initial {
// Cartesian-interleaved. Orthogonalize candidate support rows. Store the original constraints
// and a scalar exact KKT matrix in the unconditioned patch basis.
struct Mass {
    Matrix cartesian, constraint;
    std::vector<structure::Rational> kkt;
    structure::PgTraceId id;
    structure::Rational density;
};
[[nodiscard]] numeric::Result<Mass> assemble_mass(const structure::shell::DynamicPlate&,
                                                  const StartupLimits&, structure::PgTraceLimits,
                                                  const std::stop_token& stop = {}) noexcept;
// Re-equilibrate with the actual retained applied force minus internal
// force, not a rounded correction to the load. All axes share the factor.
[[nodiscard]] numeric::Result<structure::PgValues>
equilibrate(const structure::shell::DynamicPlate&, Mass&&, structure::PgChartInput,
            structure::PgTraceLimits, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1::initial
