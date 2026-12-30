#pragma once

#include "io/case_history.hpp"
#include "io/flutter_search.hpp"

namespace uvlas::app {
// Only the equilibrium is transferred. The search, branch, interval and
// speed are borrowed for the duration of the call.
struct FlutterVisitor {
    virtual ~FlutterVisitor() = default;
    [[nodiscard]] virtual numeric::Result<void>
    visit(const io::FlutterSearch&, const io::FlutterBranch&, const io::FlutterInterval&,
          const io::Rational& speed, io::CaseHistory::Owner, const std::stop_token&) noexcept = 0;
};
// Visit each connected interval from its lower endpoint, using the last
// corrected equilibrium of each branch for prediction. This does not
// certify coverage of the intervals or the existence of a flutter boundary.
[[nodiscard]] numeric::Result<void> visit_flutter(const io::CheckedCase&,
                                                  const std::filesystem::path& si, FlutterVisitor&,
                                                  const std::stop_token& = {}) noexcept;
} // namespace uvlas::app
