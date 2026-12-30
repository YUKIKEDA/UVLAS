#pragma once
#include "numeric/eigenpair.hpp"

#include <boost/multiprecision/cpp_int.hpp>

namespace uvlas::numeric {
struct RateInterval {
    boost::multiprecision::cpp_rational lower, upper;
    bool operator==(const RateInterval&) const = default;
};
struct PrincipalRates {
    RateInterval growth;            // log(|z|)/h in 1/s
    RateInterval angular_frequency; // arg(z)/h in rad/s, phase in (-pi,pi]
};
struct MultiplierRates {
    RootKind kind;
    bool at_static_boundary;
    std::optional<PrincipalRates> principal; // absent only at z=0
};
// Supply the physical multiplier (PairCheck::eigenvalue), never the scaled
// backend value. Bounds cover only evaluation of the given words, not
// errors in extraction or discretization. One step cannot select an alias.
[[nodiscard]] Result<MultiplierRates>
multiplier_rates(Multiplier, const boost::multiprecision::cpp_rational& step,
                 const std::stop_token& = {}) noexcept;
// Only the restored physical multiplier may be used with the Case step.
struct CheckedRates {
    PairCheck pair;
    MultiplierRates rates;
};
[[nodiscard]] Result<CheckedRates> with_rates(Result<PairCheck>&&,
                                              const boost::multiprecision::cpp_rational& step,
                                              const std::stop_token& = {}) noexcept;
} // namespace uvlas::numeric
