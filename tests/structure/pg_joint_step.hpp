#pragma once
#include "pg_beam_mixed.hpp"

#include <cstdint>
namespace pg_step {
using namespace pg_mixed;
enum class Joint : std::uint8_t { Step, Fold, Tee, Cross };
struct Face {
    Model model;
    M displacement, external, reaction;
};
void check(Joint joint, const std::vector<Face>& faces, const M& trace);
} // namespace pg_step
