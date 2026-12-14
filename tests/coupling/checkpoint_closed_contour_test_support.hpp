#pragma once

#include "coupling/discrete_nonpenetration.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>

namespace contour_checkpoint_test {

enum class Mode : std::uint8_t { Save, Parallel, Serial };

struct Replay {
    std::size_t workers{};
    Mode mode{};
    std::array<std::string, 3> manifest_sha256;

    void verify(const uvlas::coupling::detail::DiscreteCirculationLoads&) const;
};

Replay read_request();

} // namespace contour_checkpoint_test
