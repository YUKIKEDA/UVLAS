#pragma once
#include <array>
#include <cstddef>
#include <vector>

namespace uvlas::coupling::detail {
class PgBeamRestShell;
}
namespace uvlas::structure {
struct PgSparseChartIdentity;
}

namespace pg_mixed {
struct Prepared {
    const uvlas::coupling::detail::PgBeamRestShell& owner;
    const uvlas::structure::PgSparseChartIdentity& chart;
};
struct Chain {
    using Blocks = std::vector<std::array<double, 36>>;
    Blocks stiffness, mass;
};
Chain circular_chain(std::size_t count);
struct Shell {
    const Prepared* prepared{};
    std::size_t interior{};
    std::vector<double> stiffness, mass;
    std::vector<double> eigenvalues, basis, reactions, physical_k, physical_m, physical_c;
};
void joined_spectrum(std::size_t count, Shell&);
} // namespace pg_mixed
