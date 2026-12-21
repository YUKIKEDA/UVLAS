#pragma once
#include "numeric/failure.hpp"

#include <span>
#include <stop_token>
#include <vector>

namespace uvlas::numeric {
using KrylovVector = std::vector<double>;
// One immutable linearization and one fixed right preconditioner per call.
// All vectors have the same order. The original residual b-Ax is evaluated
// separately at each candidate, in the original physical row units.
class KrylovOperator {
public:
    virtual ~KrylovOperator() = default;
    virtual Result<KrylovVector> apply(std::span<const double>, const std::stop_token&) const = 0;
    virtual Result<KrylovVector> precondition(std::span<const double>,
                                              const std::stop_token&) const = 0;
    virtual Result<KrylovVector> residual(std::span<const double> high, std::span<const double> low,
                                          const std::stop_token&) const = 0;
};
struct KrylovBudget {
    std::uint64_t bytes; // vector payload, excluding caller's operator storage and scratch
    unsigned restart = 64, actions = 512; // includes original residual checks
};
struct Correction {
    KrylovVector value, low, residual; // certified solution is value + low
    unsigned actions{}, cycles{};
    double maximum_scaled{};
};
[[nodiscard]] Result<Correction> gmres(const KrylovOperator&, std::span<const double> scales,
                                       double relative, KrylovBudget,
                                       const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::numeric
