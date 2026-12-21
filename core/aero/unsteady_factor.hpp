#pragma once
#include "aero/unsteady.hpp"

#include <Eigen/LU>

namespace uvlas::aero::detail::endpoint {
using Factor = Eigen::FullPivLU<Eigen::MatrixXd>;
enum class Request { Value, Explicit, Implicit };
// The tangent uses the very same factorization as the value solve.
// Reserve all local P1 calls before constructing the first trial.
numeric::Result<UnsteadySolution> factor(const UnsteadyInput&, UnsteadyLimits, std::stop_token,
                                         Request, Factor&) noexcept;
// Internal synchronous action. The caller owns the fixed state and its LU.
// Failures propagate to the operator adapter before crossing the public API.
std::vector<TransportVector> position_action(const UnsteadyInput&, const UnsteadySolution&,
                                             const Factor&, std::span<const MaterialPosition>,
                                             const UnsteadyLimits&, P1Usage&, std::stop_token);
} // namespace uvlas::aero::detail::endpoint
