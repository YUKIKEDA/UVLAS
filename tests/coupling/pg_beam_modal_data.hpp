#pragma once
#include <array>
#include <cstddef>
#include <vector>

namespace pg_mixed {
struct Chain {
    using Blocks = std::vector<std::array<double, 36>>;
    Blocks stiffness, mass;
};
Chain circular_chain(std::size_t count);
struct Shell {
    std::size_t interior{};
    std::vector<double> stiffness, mass;
    std::vector<double> eigenvalues, basis, reactions, physical_k, physical_m;
};
void joined_spectrum(std::size_t count, Shell&);
} // namespace pg_mixed
