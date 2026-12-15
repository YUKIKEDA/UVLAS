#pragma once

#include <uvlas/core/build_info.hpp>

namespace uvlas::test {

// Both test writers feed a fresh process running this exact image. An
// unverifiable build cannot pass the receiver's same-environment check.
[[nodiscard]] inline bool initial_resume_build_known() noexcept {
    const auto build = build_info();
    return !build.uncommitted_changes && !build.commit.empty() && build.commit != "unknown";
}

inline constexpr char initial_resume_build_error[] =
    "Checkpoint test requires a known commit and no uncommitted changes. Rebuild both test images.";

} // namespace uvlas::test
