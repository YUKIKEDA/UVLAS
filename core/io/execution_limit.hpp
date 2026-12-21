#pragma once
#include "io/schema_detail.hpp"
#include "numeric/execution.hpp"

#include <limits>
namespace uvlas::io::schema_detail {
// Floor the exact SI duration once. Both fresh and resumed runs use this rule.
inline numeric::ExecutionLimit execution_limit(const Rational& seconds, std::int64_t iterations) {
    check(seconds > 0 && iterations >= 0);
    const boost::multiprecision::cpp_int nanos =
        numerator(seconds) * 1000000000 / denominator(seconds);
    admit(nanos <= std::numeric_limits<std::uint64_t>::max());
    return {nanos.convert_to<std::uint64_t>(), static_cast<std::uint64_t>(iterations)};
}
} // namespace uvlas::io::schema_detail
