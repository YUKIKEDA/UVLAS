#pragma once
#include "io/case_history.hpp"
#include "io/flutter_arnoldi.hpp"
#include "structure/pg_trace_detail.hpp"

#include <cmath>

namespace uvlas::io {
struct ModeBinding;
struct CheckedMode;
namespace flutter_detail {
void verify_regularity(const StaticInput&, const CaseHistory::Regularity&);
void verify_modes(const ModeBinding&, std::span<const CheckedMode>, structure::trace_detail::Work&);

inline numeric::PairAccuracy accuracy_for(const FlutterRequirements& req, std::uint64_t scope) {
    const auto convert = [scope](const FlutterTolerance& t) {
        // Round towards zero so the binary budget never exceeds the exact Case budget.
        auto b = t.budget.convert_to<double>();
        if (!std::isfinite(b) || t.budget < 0)
            throw numeric::Code::PrecisionUnresolved;
        if (Rational(b) > t.budget)
            b = std::nextafter(b, 0.);
        return numeric::EigenTolerance{b, t.observation, scope};
    };
    numeric::PairAccuracy accuracy{convert(req.residual), convert(req.normalization), {}};
    if (req.backward)
        accuracy.backward = convert(*req.backward);
    return accuracy;
}
} // namespace flutter_detail
} // namespace uvlas::io
