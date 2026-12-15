#pragma once
#include "../coupling/pg_beam_modal_data.hpp"
#include "pg_beam_mixed.hpp"

namespace pg_mixed {
struct Modes {
    V squared;
    M vectors;
};
Modes modes(const M& basis, const M& root, const M& mass);
void check_series(const Model&, const Rule&);
} // namespace pg_mixed
