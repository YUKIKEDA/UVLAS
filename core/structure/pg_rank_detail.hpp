#pragma once
#include "structure/pg_rank.hpp"

namespace uvlas::structure::rank_detail {
using numeric::Code;
struct Work {
    PgRankLimits limits{};
    const std::stop_token& stop;
    std::uint64_t used{};
    void charge(std::uint64_t count = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (count > limits.actions - used)
            throw Code::ResourceExceeded;
        used += count;
    }
};
void partition(PgRankData&, std::span<const PgPoint>, Work&);
} // namespace uvlas::structure::rank_detail
