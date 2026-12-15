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
} // namespace pg_mixed
