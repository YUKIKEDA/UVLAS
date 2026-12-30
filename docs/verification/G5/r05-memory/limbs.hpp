#pragma once
#include "numeric/exact_storage.hpp"
#include "numeric/owned_array.hpp"

namespace r05 {
struct Snapshot {
    const uvlas::numeric::LimbBudget& scope;
    Count input;
    const uvlas::numeric::ArrayBudget& arrays;
    ~Snapshot() {
        auto* file = std::fopen("limbs.csv", "a");
        if (!file ||
            std::fprintf(file, "%llu,%llu,%llu,%llu,%d,%llu,%d\n", input,
                         static_cast<Count>(scope.peak()), static_cast<Count>(scope.forecast()),
                         static_cast<Count>(scope.held()), scope.denied() ? 1 : 0,
                         static_cast<Count>(arrays.used()), arrays.denied() ? 1 : 0) < 0 ||
            std::fclose(file) != 0)
            std::abort();
    }
};
} // namespace r05
