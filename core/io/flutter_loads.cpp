#include "io/flutter_loads.hpp"

#include "aero/p1_exponent.hpp"
#include "coupled/pg_grid.hpp"
#include "numeric/mass_detail.hpp"
#include "structure/pg_chart_detail.hpp"

#include <algorithm>
#include <cmath>

namespace uvlas::io {
namespace {
using Q = Rational;
using I = LoadInterval;
using C = LoadTransfer;
using numeric::Code;
using structure::trace_detail::Work;

I add(const I& a, const I& b) {
    return {a.lower + b.lower, a.upper + b.upper};
}
I negative(const I& a) {
    return {-a.upper, -a.lower};
}
I product(const I& a, const I& b) {
    const std::array<Q, 4> p{a.lower * b.lower, a.lower * b.upper, a.upper * b.lower,
                             a.upper * b.upper};
    const auto [lo, hi] = std::minmax_element(p.begin(), p.end());
    return {*lo, *hi};
}
I square(const I& a) {
    const Q x = a.lower * a.lower, y = a.upper * a.upper;
    return {a.lower <= 0 && a.upper >= 0 ? Q{} : std::min(x, y), std::max(x, y)};
}
I norm(const C& a) {
    return add(square(a.real), square(a.imag));
}
C dot_term(const C& a, const C& b) {
    return {add(product(a.real, b.real), product(a.imag, b.imag)),
            add(product(a.real, b.imag), negative(product(a.imag, b.real)))};
}
void check(Work& work, const I& a) {
    work.check(a.lower);
    work.check(a.upper);
}
Q exact(numeric::WordPair a) {
    if (!std::isfinite(a.hi) || !std::isfinite(a.lo))
        throw Code::Nonfinite;
    return Q(a.hi) + Q(a.lo);
}
void validate(const CheckedMode& mode, const aero::Position& origin) {
    const auto& s = mode.pair.stamp;
    const auto& loads = mode.endpoint_loads;
    const auto& key = loads.real.key;
    if (mode.pair.side != numeric::PairSide::Right || key != loads.imag.key ||
        key.model != s.model || key.generation != s.generation || key.trial != s.trial)
        throw Code::StaleGeneration;
    for (const auto* load : {&loads.real, &loads.imag})
        for (std::size_t i = 0; i < origin.size(); ++i)
            if (exact(load->origin[i]) != exact(origin[i]))
                throw Code::StaleGeneration;
}
I read(const coupled::j1::EndpointLoad& load, std::size_t i, Work& work) {
    const auto& p = load.local[i];
    if (!aero::detail::p1::packed_exponent(p.exponent) || !std::isfinite(load.mapping[i]) ||
        !std::isfinite(load.solve[i]) || load.mapping[i] < 0 || load.solve[i] < 0)
        throw Code::InvalidInput;
    const auto [center, local] = coupled::j1::grid::read(p);
    const Q width = local + Q(load.mapping[i]) + Q(load.solve[i]);
    I x{center - width, center + width};
    check(work, x);
    return x;
}

struct Overlap {
    Q real, imag;
};
Overlap displacement(const CheckedMode& a, numeric::MassField u, const CheckedMode& b,
                     numeric::MassField v, Work& work) {
    if (u.real.empty() || u.real.size() > work.cap.rows)
        throw Code::ResourceExceeded;
    numeric::mass_detail::Work budget{work.stop, work.cap.actions - work.actions};
    const numeric::mass_detail::Products mass{budget, u.real.size(), work.cap.integer_bits};
    mass.validate({&u, 1}, {&v, 1});
    const auto [x, y] = mass.dot(u, v);
    const auto [r, s] = mass.dot(v, u);
    if (x != r || y != -s)
        throw Code::InvalidInput;
    work.actions = work.cap.actions - budget.remaining;
    // Bring the parent displacement to the same endpoint as the load.
    // D = conj(lambda_a) lambda_b u* M v, never a division by a multiplier.
    const auto& l = a.pair.eigenvalue;
    const auto& m = b.pair.eigenvalue;
    const Q ar = exact(l.real), ai = exact(l.imag), br = exact(m.real), bi = exact(m.imag);
    const Q real = ar * br + ai * bi, imag = ar * bi - ai * br;
    Overlap d{real * x - imag * y, real * y + imag * x};
    work.check(d.real);
    work.check(d.imag);
    return d;
}

LoadChannel channel(const EndpointLoads& a, const EndpointLoads& b, std::size_t offset,
                    const Overlap& d, Work& work) {
    I norm_a{}, norm_b{};
    C l{};
    for (std::size_t i = offset; i < offset + 3; ++i) {
        C u{read(a.real, i, work), read(a.imag, i, work)};
        C v{read(b.real, i, work), read(b.imag, i, work)};
        norm_a = add(norm_a, norm(u));
        norm_b = add(norm_b, norm(v));
        const auto t = dot_term(u, v);
        l = {add(l.real, t.real), add(l.imag, t.imag)};
        for (auto* x : {&norm_a, &norm_b, &l.real, &l.imag})
            check(work, *x);
    }
    if (norm_a.lower == 0 || norm_b.lower == 0)
        return {};
    const I numerator = norm(l), denominator = product(norm_a, norm_b);
    check(work, numerator);
    check(work, denominator);
    I mac{numerator.lower / denominator.upper, numerator.upper / denominator.lower};
    // Cauchy-Schwarz holds for every realization of the load intervals.
    mac.upper = std::min(Q(1), mac.upper);
    check(work, mac);
    LoadChannel out{std::move(mac), std::nullopt};
    const Q den = d.real * d.real + d.imag * d.imag;
    work.check(den);
    if (den == 0 || numerator.lower == 0)
        return out;
    // L/D cancels arbitrary independent complex scaling of the eigenvectors.
    const Q x = d.real / den, y = d.imag / den;
    auto result = dot_term({{x, x}, {y, y}}, l);
    check(work, result.real);
    check(work, result.imag);
    out.transfer = std::move(result);
    return out;
}
} // namespace

numeric::Result<LoadComparison> flutter_detail::compare_endpoint_loads(
    const CheckedMode& a, numeric::MassField u, const CheckedMode& b, numeric::MassField v,
    structure::PgTraceLimits cap, const std::stop_token& stop) noexcept {
    return structure::trace_detail::attempt([&] {
        Work work{cap, stop};
        structure::chart_detail::storage<LoadComparison>(work, 1, 12);
        const auto& origin = a.endpoint_loads.real.origin;
        validate(a, origin);
        validate(b, origin);
        const auto d = displacement(a, u, b, v, work);
        return LoadComparison{channel(a.endpoint_loads, b.endpoint_loads, 0, d, work),
                              channel(a.endpoint_loads, b.endpoint_loads, 3, d, work)};
    });
}
numeric::Result<LoadComparison> compare_endpoint_loads(const TrackedSpectrum& a, std::size_t i,
                                                       const TrackedSpectrum& b, std::size_t j,
                                                       structure::PgTraceLimits cap,
                                                       const std::stop_token& stop) noexcept {
    if (i >= a.roots.size() || j >= b.roots.size() || a.roots.size() != a.modes.size() ||
        b.roots.size() != b.modes.size())
        return std::unexpected(numeric::Failure(Code::InvalidInput, "flutter.loads"));
    if (a.trial.branch != b.trial.branch || a.roots[i].pair.stamp.generation != a.trial.attempt ||
        b.roots[j].pair.stamp.generation != b.trial.attempt)
        return std::unexpected(numeric::Failure(Code::StaleGeneration, "flutter.loads"));
    return flutter_detail::compare_endpoint_loads(a.roots[i], a.modes[i].field(), b.roots[j],
                                                  b.modes[j].field(), cap, stop);
}
} // namespace uvlas::io
