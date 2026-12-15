#pragma once

#include "aero/certified_trigonometry_private.hpp"
#include "structure/pg_rank_storage.hpp"

#include <algorithm>
#include <span>

namespace uvlas::coupling::detail::beam_planar {
namespace m = aero::detail::p1;
using I = m::Interval;
using core::FailureCode;
using structure::detail::partition_fail;

// One free angle at the right of each member. All forces are dead loads
// along a common transverse direction. No axial or shear strain is suppressed.
struct Row {
    structure::ExactRational cut;
    I length, scale, axial, shear, bending, force;
    I position_scale, angle_scale, prior_along, prior_lateral;
    I angle, candidate, along, lateral;
    I gradient, diagonal, off, correction;
};

struct Policy {
    std::uint64_t iterations{}, searches{};
    I minimum_step, correction;
};

class Chain {
    std::span<Row> rows;
    m::Work& work;
    I pi;
    [[nodiscard]] I add(const I& a, const I& b) const {
        return m::add(a, b, work);
    }
    [[nodiscard]] I sub(const I& a, const I& b) const {
        return m::subtract(a, b, work);
    }
    [[nodiscard]] I mul(const I& a, const I& b) const {
        return m::multiply(a, b, work);
    }
    [[nodiscard]] I div(const I& a, const I& b) const {
        return m::divide(a, b, work);
    }
    static I half(const I& a) {
        return m::scale(a, -1);
    }

    // Condense the two translational strains exactly. With t = (a+b)/2,
    // d = (b-a)/2, z = sinc(d), A = EA, S = GA_s and cut load P,
    // the non-bending potential per unit material length is
    // -scale P z sin(t) - (P z)^2 (sin(t)^2/A + cos(t)^2/S)/2.
    // Differentiate this same potential twice, including the geometric terms.
    void element(Row& r, Row* left) const {
        const auto a = left ? left->candidate : m::integer(0);
        const auto b = r.candidate;
        const auto d = half(sub(b, a));
        const auto limit = sub(pi, div(m::integer(1), m::integer(10000)));
        if (m::compare(m::absolute(m::scale(d, 1)).upper, limit.lower) >= 0)
            partition_fail(FailureCode::ChartSingular);
        const auto tr = m::sine_cosine(half(add(a, b)), m::PhaseUnits::Radians, pi, work);
        const auto& s = tr.sine;
        const auto& c = tr.cosine;
        const auto one = m::integer(1);
        auto z = one, dz = m::integer(0), ddz = div(m::integer(-1), m::integer(3));
        if (m::absolute(d).upper.mantissa != 0) {
            const auto rel = m::sine_cosine(d, m::PhaseUnits::Radians, pi, work);
            z = div(rel.sine, d);
            dz = div(sub(rel.cosine, z), d);
            ddz = sub(m::negate(z, work), div(m::scale(dz, 1), d));
        }
        const auto pz = mul(r.force, z);
        const auto u = add(r.scale, div(mul(pz, s), r.axial));
        const auto v = div(mul(pz, c), r.shear);
        const auto lz = mul(r.length, z);
        r.along = mul(lz, sub(mul(c, u), mul(s, v)));
        r.lateral = mul(lz, add(mul(s, u), mul(c, v)));

        const auto delta = sub(div(one, r.axial), div(one, r.shear));
        const auto B = add(div(mul(s, s), r.axial), div(mul(c, c), r.shear));
        const auto D = mul(mul(s, c), delta);
        const auto lp = mul(r.length, r.force);
        const auto scale_cos = mul(r.scale, c);
        const auto gz = mul(lp, add(mul(r.scale, s), mul(pz, B)));
        const auto gt = m::negate(mul(r.force, r.along), work);
        const auto gd = m::negate(mul(gz, dz), work);
        const auto tt =
            mul(mul(lp, z), sub(mul(r.scale, s), mul(pz, mul(sub(mul(c, c), mul(s, s)), delta))));
        const auto td = m::negate(mul(mul(lp, dz), add(scale_cos, m::scale(mul(pz, D), 1))), work);
        const auto dd =
            m::negate(add(mul(gz, ddz), mul(mul(lp, r.force), mul(B, mul(dz, dz)))), work);
        const auto k = div(r.bending, r.length);
        const auto moment = mul(k, sub(b, a));
        const auto diag = add(k, half(half(add(tt, dd))));
        r.gradient = add(moment, half(add(gt, gd)));
        r.diagonal = add(diag, half(td));
        r.off = sub(half(half(sub(tt, dd))), k);
        if (left) {
            left->gradient = add(left->gradient, sub(half(sub(gt, gd)), moment));
            left->diagonal = add(left->diagonal, sub(diag, half(td)));
        }
    }

    [[nodiscard]] I assemble() const {
        Row* left = nullptr;
        for (auto& r : rows) {
            element(r, left);
            left = &r;
        }
        auto sum = m::integer(0);
        for (const auto& r : rows)
            sum = add(sum, mul(r.gradient, r.gradient));
        return sum;
    }

    // The condensed Hessian of the stable clamped branch is tridiagonal.
    // Reject a nonpositive pivot; never regularize the original balance.
    void solve() const {
        const Row* left = nullptr;
        for (auto& r : rows) {
            r.correction = m::negate(r.gradient, work);
            if (left) {
                const auto ratio = div(r.off, left->diagonal);
                r.diagonal = sub(r.diagonal, mul(ratio, r.off));
                r.correction = sub(r.correction, mul(ratio, left->correction));
            }
            if (r.diagonal.lower.mantissa <= 0)
                partition_fail(FailureCode::NonlinearUnconverged);
            left = &r;
        }
        const Row* right = nullptr;

        for (auto i = rows.size(); i > 0; --i) {
            auto& r = rows[i - 1];
            if (right)
                r.correction = sub(r.correction, mul(right->off, right->correction));
            r.correction = div(r.correction, r.diagonal);
            right = &r;
            r.prior_along = r.along;
            r.prior_lateral = r.lateral;
        }
    }

    [[nodiscard]] bool small_correction(const Policy& policy) const {
        // Absolute sums bound every world component even for a rotated basis.
        auto x = m::integer(0), y = x;
        for (const auto& r : rows) {
            x = add(x, sub(r.along, r.prior_along));
            y = add(y, sub(r.lateral, r.prior_lateral));
            const auto shift = add(m::absolute(x), m::absolute(y));
            if (m::compare(shift.upper, mul(r.position_scale, policy.correction).lower) > 0 ||
                m::compare(m::absolute(r.correction).upper,
                           mul(r.angle_scale, policy.correction).lower) > 0)
                return false;
        }
        return true;
    }

public:
    Chain(std::span<Row> data, m::Work& arithmetic)
        : rows(data), work(arithmetic), pi(m::pi_constant(work)) {}
    void run(const Policy& policy) const {
        auto norm = assemble();
        const auto armijo = div(m::integer(1), m::integer(10000));
        for (std::uint64_t i = 0; i < std::min<std::uint64_t>(30, policy.iterations); ++i) {
            solve();
            auto step = m::integer(1);
            bool accepted = false;
            for (std::uint64_t j = 0; j < std::min<std::uint64_t>(12, policy.searches) &&
                                      m::compare(step.upper, policy.minimum_step.upper) >= 0;
                 ++j) {
                for (auto& r : rows) {
                    // Each candidate is a point. Do not propagate an interval
                    // from one Newton iteration into the next.
                    const auto angle = add(r.angle, mul(step, r.correction)).lower;
                    r.candidate = {angle, angle};
                }
                I next;
                try {
                    next = assemble();
                } catch (const structure::detail::PartitionAbort& error) {
                    if (error.failure.code != FailureCode::ChartSingular &&
                        error.failure.code != FailureCode::GeometryInvalid)
                        throw;
                    step = half(step);
                    continue;
                }
                // The exact Newton direction solves H p = -g. For ||g||²
                // the directional derivative is -2 ||g||².
                const auto bound = mul(norm, sub(m::integer(1), m::scale(mul(armijo, step), 1)));
                if (m::compare(next.upper, bound.lower) <= 0) {
                    for (auto& r : rows)
                        r.angle = r.candidate;
                    norm = next;
                    accepted = true;
                    break;
                }
                step = half(step);
            }
            if (!accepted)
                partition_fail(FailureCode::NonlinearUnconverged);
            if (small_correction(policy))
                return; // original uncondensed residuals checked by the caller
        }
        partition_fail(FailureCode::NonlinearUnconverged);
    }
};
} // namespace uvlas::coupling::detail::beam_planar
