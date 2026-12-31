#pragma once
#include "io/branch_corrector.hpp"
#include "io/checkpoint_fields.hpp"
#include "io/checkpoint_manifest.hpp"
#include "io/static_execution.hpp"

namespace uvlas::io {
// The prepared point supplies the fixed-window problem, not the current
// speed, branch, remaining execution allowance or a saved solver state.
[[nodiscard]] numeric::Result<Fingerprints>
flutter_fingerprints(const StaticInput&, const StaticRunLimits&,
                     const coupled::j1::TransientControls&, const std::optional<BranchCorrection>&,
                     structure::PgTraceLimits, checkpoint_detail::RequirementLimits,
                     const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
