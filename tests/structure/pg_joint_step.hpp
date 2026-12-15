#pragma once
#include "pg_beam_mixed.hpp"
namespace pg_step {
using namespace pg_mixed;
struct Face {
    Model model;
    M displacement, external, reaction;
};
void check(const Face& left, const Face& right, const M& trace);
} // namespace pg_step
