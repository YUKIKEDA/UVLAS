#pragma once
#include "aero/p1_work.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::aero::detail::p1 {
using Counter = std::uint64_t;
inline Counter checked_add(Counter a, Counter b) {
    if (a > std::numeric_limits<Counter>::max() - b)
        throw numeric::Code::ResourceExceeded;
    return a + b;
}
inline Counter checked_product(Counter a, Counter b) {
    if (a && b > std::numeric_limits<Counter>::max() / a)
        throw numeric::Code::ResourceExceeded;
    return a * b;
}
inline void admit(P1Cost cost, const std::optional<P1Limits>& limits) {
    if (!limits)
        return;
    if (limits->mode != Admission::Estimate)
        throw numeric::Code::Unsupported;
    const auto& c = limits->capacity;
    if (c.steps < cost.steps || c.workspace_bytes < cost.workspace_bytes ||
        c.result_bytes < cost.result_bytes || c.boost_forecast < cost.boost_forecast)
        throw numeric::Code::ResourceExceeded;
}
inline void combine(P1Usage& a, const P1Usage& b) {
    a.steps = checked_add(a.steps, b.steps);
    a.contour_calls = checked_add(a.contour_calls, b.contour_calls);
    a.analytic_calls = checked_add(a.analytic_calls, b.analytic_calls);
    a.gauss_calls = checked_add(a.gauss_calls, b.gauss_calls);
    if (a.steps > a.reservation.steps)
        throw numeric::Code::ResourceExceeded;
}
// A lexical scope belonging to one synchronous local evaluation. Only
// the static program expansion executes symbolic interval instructions.
struct Meter;
inline thread_local Meter* active = nullptr;
struct Meter {
    KernelProgram program{};
    Counter limit, live_scalars{};

private:
    bool symbolic;
    friend const KernelSchedule& ::uvlas::aero::detail::kernel_schedule();
    friend bool expanding();
    friend bool interval_instruction();

public:
    explicit Meter(Counter cap) : limit(cap), symbolic(false) {
        if (active)
            throw numeric::Code::InvalidInput;
        active = this;
    }
    ~Meter() {
        active = nullptr;
    }
    Meter(const Meter&) = delete;
    Meter& operator=(const Meter&) = delete;
    void consume(Counter n) {
        if (n > limit - program.steps)
            throw numeric::Code::ResourceExceeded;
        program.steps += n;
    }
    KernelProgram take() {
        const auto block = program;
        program = {};
        live_scalars = 0;
        return block;
    }
};
// Each scalar primitive has a temporary instruction sequence. Keep the
// maximum over nested calls, restoring the caller's live slots on return.
// Jet results have separate permanent slots and are never reclaimed here.
struct ScalarFrame {
    Counter start = active ? active->live_scalars : 0;
    ~ScalarFrame() {
        if (active)
            active->live_scalars = start;
    }
};
inline bool expanding() {
    return active && active->symbolic;
}
inline bool interval_instruction() {
    if (!active)
        return false;
    active->consume(1);
    ++active->live_scalars;
    active->program.scalar_slots = std::max(active->program.scalar_slots, active->live_scalars);
    return active->symbolic;
}
inline void jet_instruction() {
    if (active)
        active->program.jet_slots = checked_add(active->program.jet_slots, 1);
}
inline void exact_instruction(Counter n) {
    if (active) {
        active->consume(n);
        active->program.exact_slots = checked_add(active->program.exact_slots, n);
    }
}
inline void candidates(Counter n) {
    if (active)
        active->consume(n);
}
} // namespace uvlas::aero::detail::p1
