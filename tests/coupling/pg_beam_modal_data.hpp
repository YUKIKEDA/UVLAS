#pragma once
#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace uvlas::coupling::detail {
class PgBeamRestShell;
struct PgBeamRestSpectrum;
} // namespace uvlas::coupling::detail
namespace uvlas::structure {
struct PgSparseChartIdentity;
}

namespace pg_mixed {
struct Prepared {
    const uvlas::coupling::detail::PgBeamRestShell& owner;
    const uvlas::structure::PgSparseChartIdentity& chart;
    std::function<void(const uvlas::coupling::detail::PgBeamRestSpectrum&, std::size_t)> recover;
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
