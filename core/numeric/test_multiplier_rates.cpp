#include "numeric/multiplier_rates.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <limits>

namespace {
using namespace uvlas::numeric;
using Q = boost::multiprecision::cpp_rational;
using Z = boost::multiprecision::cpp_int;
using Ref = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<120>>;
void encloses(const RateInterval& r, const Ref& value) {
    REQUIRE(Ref(r.lower) <= value);
    REQUIRE(Ref(r.upper) >= value);
    REQUIRE(Ref(r.upper - r.lower) <= ldexp(abs(value), -190));
}
TEST_CASE("Wake duration comparison preserves the common sample rate", "[J1-D07][N4-06]") {
    const Multiplier one{{1, 0}, {}}, y{{}, {2, 0}}, opposite{{-1, 0}, {}};
    const Q h(1, 4);
    const auto g = same_step_growth(one, y, h);
    REQUIRE(g);
    encloses(*g, 4 * log(Ref(2)));
    const auto phase = compare_same_step(one, y, h);
    REQUIRE(phase);
    encloses(phase->angular_difference, 2 * acos(Ref(-1)));
    encloses(phase->fine_hz, 1);
    REQUIRE(phase->coarse_turns == 0);
    const auto ties = same_step_growth(one, opposite, h);
    REQUIRE(ties);
    REQUIRE(ties->lower == 0);
    REQUIRE(ties->upper == 0);
    REQUIRE_FALSE(compare_same_step(one, opposite, h));
    REQUIRE_FALSE(same_step_growth(one, {}, h));
    const auto small = same_step_growth(one, {{1, 0x1p-90}, {}}, h);
    REQUIRE(small);
    encloses(*small, 4 * log(Ref(1) + ldexp(Ref(1), -90)));
    const auto cut = compare_same_step({{-1, 0}, {0x1p-80, 0}}, {{-1, 0}, {-0x1p-80, 0}}, h);
    REQUIRE(cut);
    REQUIRE(cut->coarse_turns == -1);
    encloses(cut->angular_difference, 8 * atan(ldexp(Ref(1), -80)));
}
TEST_CASE("Physical multipliers retain both words across all quadrants", "[J1-D07][N4-06]") {
    const Q step(7, 23);
    const Ref inverse = Ref(23) / 7;
    // Independent 120-decimal-digit polar coordinates for the stored words.
    for (const double x : {-2., -1., 0., 1., 2.})
        for (const double y : {0.125, 0.5, 1., 1.5, 2., 4.}) {
            CAPTURE(x, y);
            const Multiplier up{{x, 0x1p-60}, {y, -0x1p-70}}, down{up.real, {-y, 0x1p-70}};
            const auto a = multiplier_rates(up, step), b = multiplier_rates(down, step);
            REQUIRE(a);
            REQUIRE(b);
            REQUIRE(a->kind == RootKind::Oscillatory);
            REQUIRE_FALSE(a->at_static_boundary);
            REQUIRE(a->principal);
            REQUIRE(b->principal);
            const Ref re = Ref(x) + Ref(up.real.lo), im = Ref(y) + Ref(up.imag.lo);
            encloses(a->principal->growth, log(sqrt(re * re + im * im)) * inverse);
            encloses(a->principal->angular_frequency, atan2(im, re) * inverse);
            REQUIRE(a->principal->growth == b->principal->growth);
            REQUIRE(a->principal->angular_frequency.lower ==
                    -b->principal->angular_frequency.upper);
            REQUIRE(a->principal->angular_frequency.upper ==
                    -b->principal->angular_frequency.lower);
        }
}
TEST_CASE("Principal logarithm distinguishes zero and the branch cut", "[J1-D07][N4-06]") {
    const auto zero = multiplier_rates({{2, -2}, {3, -3}}, 1);
    REQUIRE(zero);
    REQUIRE(zero->kind == RootKind::Zero);
    REQUIRE_FALSE(zero->principal);
    REQUIRE_FALSE(zero->at_static_boundary);
    const auto one = multiplier_rates({{0.5, 0.5}, {-1, 1}}, 1);
    REQUIRE(one);
    REQUIRE(one->kind == RootKind::PositiveReal);
    REQUIRE(one->at_static_boundary);
    REQUIRE(one->principal);
    REQUIRE(one->principal->growth == RateInterval{});
    REQUIRE(one->principal->angular_frequency == RateInterval{});
    const Ref pi = acos(Ref(-1));
    for (double sign : {1., -1.}) {
        const auto cut = multiplier_rates({{-1, 0}, {sign * 0., -0.}}, Q(1, 3));
        REQUIRE(cut);
        REQUIRE(cut->kind == RootKind::NegativeReal);
        REQUIRE_FALSE(cut->at_static_boundary);
        REQUIRE(cut->principal);
        REQUIRE(cut->principal->growth == RateInterval{});
        encloses(cut->principal->angular_frequency, 3 * pi);
        const auto axis = multiplier_rates({{0, 0}, {sign, 0}}, Q(1, 3));
        REQUIRE(axis);
        REQUIRE(axis->principal);
        REQUIRE(axis->principal->growth == RateInterval{});
        encloses(axis->principal->angular_frequency, sign * 3 * pi / 2);
        const auto near =
            multiplier_rates({{-1, 0}, {0, sign * std::numeric_limits<double>::denorm_min()}}, 1);
        REQUIRE(near);
        REQUIRE(near->kind == RootKind::Oscillatory);
        REQUIRE(near->principal);
        REQUIRE(near->principal->angular_frequency.lower * sign > 0);
        REQUIRE(near->principal->growth.lower > 0);
    }
}
TEST_CASE("Low words resolve growth below the binary64 subnormal range", "[J1-D07][N4-06]") {
    constexpr double tiny = std::numeric_limits<double>::denorm_min();
    const Q e(1, Z(1) << 1074);
    const auto z = multiplier_rates({{1, 0}, {0, tiny}}, e);
    REQUIRE(z);
    REQUIRE(z->principal);
    const auto& v = *z->principal;
    // log(1+e^2)/(2e) and atan(e)/e via elementary integral bounds.
    REQUIRE(v.growth.lower > e / 3);
    REQUIRE(v.growth.lower <= e / 2);
    REQUIRE(v.growth.upper >= e / (2 * (1 + e * e)));
    REQUIRE(v.growth.upper < e);
    REQUIRE(v.angular_frequency.lower > Q(99, 100));
    REQUIRE(v.angular_frequency.lower <= 1);
    REQUIRE(v.angular_frequency.upper >= 1 / (1 + e * e));
    for (double sign : {-1., 1.}) {
        const auto x = multiplier_rates({{1, sign * tiny}, {0, 0}}, e);
        REQUIRE(x);
        REQUIRE_FALSE(x->at_static_boundary);
        REQUIRE(x->principal);
        REQUIRE(x->principal->growth.lower * sign > Q(99, 100));
        REQUIRE(x->principal->growth.upper * sign > Q(99, 100));
        REQUIRE(x->principal->angular_frequency == RateInterval{});
    }
    for (double x : {tiny, std::numeric_limits<double>::max()}) {
        const auto extreme = multiplier_rates({{x, 0}, {0, 0}}, 1);
        REQUIRE(extreme);
        REQUIRE(extreme->principal);
        encloses(extreme->principal->growth, log(Ref(x)));
    }
    const auto mixed = multiplier_rates({{std::numeric_limits<double>::max(), 0}, {0, tiny}}, 1);
    REQUIRE(mixed);
    REQUIRE(mixed->principal);
    REQUIRE(mixed->principal->angular_frequency.lower > 0);
    REQUIRE(mixed->principal->angular_frequency.upper < e);
}
TEST_CASE("Rate conversion rejects invalid time and nonfinite words", "[J1-D07][N4-08]") {
    for (int step : {0, -1}) {
        const auto r = multiplier_rates({}, step);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::InvalidInput);
    }
    for (double bad :
         {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        for (const auto z : std::array<Multiplier, 4>{
                 {{{bad, 0}, {}}, {{0, bad}, {}}, {{}, {bad, 0}}, {{}, {0, bad}}}}) {
            const auto r = multiplier_rates(z, 1);
            REQUIRE_FALSE(r);
            REQUIRE(r.error().code == Code::Nonfinite);
        }
    }
    std::stop_source source;
    source.request_stop();
    const auto cancelled = multiplier_rates({}, 1, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
TEST_CASE("Half-step matching retains relative turns and cycles per second", "[J1-D07][N4-06]") {
    const Ref pi = acos(Ref(-1));
    const Q step(1, 4);
    for (double sign : {-1., 1.}) {
        // The fine phase is ±3pi/4, and the coarse principal phase has
        // the opposite sign. Both represent three cycles per second.
        const Multiplier coarse{{0, 0}, {-sign, 0}}, fine{{-1, 0}, {sign, 0}};
        const auto match = compare_half_step(coarse, fine, step);
        REQUIRE(match);
        REQUIRE(match->coarse_turns == sign);
        REQUIRE(match->angular_difference == RateInterval{});
        encloses(match->coarse_hz, 3);
        encloses(match->fine_hz, 3);
        const auto cut = compare_half_step({{-1, 0}, {}}, {{}, {sign, 0}}, step);
        REQUIRE(cut);
        REQUIRE(cut->coarse_turns == (sign > 0 ? 0 : -1));
        encloses(cut->coarse_hz, 2);
        encloses(cut->fine_hz, 2);
        REQUIRE(cut->angular_difference == RateInterval{});
        const auto shifted = compare_half_step({{2, 0}, {sign, 0}}, {{1, 0}, {sign, 0}}, step);
        REQUIRE(shifted);
        REQUIRE(shifted->coarse_turns == 0);
        encloses(shifted->coarse_hz, 2 * atan(Ref(1) / 2) / pi);
        encloses(shifted->fine_hz, 1);
        encloses(shifted->angular_difference, sign * 4 * atan(Ref(2)));
        // Only the low word moves the fine phase from the exact tie.
        const auto edge = compare_half_step({{1, 0}, {}}, {{0, sign * 0x1p-90}, {1, 0}}, step);
        REQUIRE(edge);
        REQUIRE(edge->coarse_turns == (sign > 0 ? 0 : 1));
        encloses(edge->coarse_hz, sign > 0 ? 0 : 4);
        encloses(edge->angular_difference, sign * 8 * atan(ldexp(Ref(1), 90)));
    }
}
TEST_CASE("Half-step comparison rejects absent and equally close aliases", "[J1-D07][N4-08]") {
    const Multiplier one{{1, 0}, {}}, axis{{}, {1, 0}};
    for (const auto& r :
         {compare_half_step({}, one, 1), compare_half_step(one, {}, 1),
          compare_half_step(one, axis, 1), compare_half_step({{-1, 0}, {}}, one, 1)}) {
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::EigenCoverageUnresolved);
    }
    const auto bad_step = compare_half_step(one, one, 0);
    REQUIRE_FALSE(bad_step);
    REQUIRE(bad_step.error().code == Code::InvalidInput);
    const auto inf = std::numeric_limits<double>::infinity();
    const auto nonfinite = compare_half_step(one, {{1, inf}, {}}, 1);
    REQUIRE_FALSE(nonfinite);
    REQUIRE(nonfinite.error().code == Code::Nonfinite);
    std::stop_source source;
    source.request_stop();
    const auto cancelled = compare_half_step(one, one, 1, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
TEST_CASE("Half-step growth is resolved independently of the phase cut", "[J1-D07][N4-06]") {
    const Multiplier one{{1, 0}, {}}, axis{{}, {1, 0}}, two{{2, 0}, {}};
    const Q step(1, 4);
    const auto tie = half_step_growth(one, axis, step);
    REQUIRE(tie);
    REQUIRE(*tie == RateInterval{});
    const auto z = half_step_growth({{3, 0}, {4, 0}}, {{1, 0}, {2, 0}}, step);
    REQUIRE(z);
    REQUIRE(*z == RateInterval{});
    for (double sign : {-1., 1.}) {
        const auto tiny = half_step_growth({{4, sign * 0x1p-260}, {}}, two, step);
        REQUIRE(tiny);
        encloses(*tiny, -4 * log1p(Ref(sign) * ldexp(Ref(1), -262)));
    }
    const auto mixed = half_step_growth({{1, 0}, {2, 0}}, {{1, 0}, {-3, 0}}, step);
    REQUIRE(mixed);
    encloses(*mixed, 2 * log(Ref(20)));
    for (auto result : {half_step_growth({}, one, step), half_step_growth(one, {}, step)}) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::EigenCoverageUnresolved);
    }
    const auto bad = half_step_growth(one, one, 0);
    REQUIRE_FALSE(bad);
    REQUIRE(bad.error().code == Code::InvalidInput);
    const auto inf =
        half_step_growth(one, {{}, {0, std::numeric_limits<double>::infinity()}}, step);
    REQUIRE_FALSE(inf);
    REQUIRE(inf.error().code == Code::Nonfinite);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = half_step_growth(one, one, step, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
}
TEST_CASE("Nearest phase lifts commute only for compatible speed and step choices",
          "[J1-D07][N4-08]") {
    // Eighth turns: exact integer angles independent of the Cartesian algorithm.
    const std::array<Multiplier, 8> z{{{{-1, 0}, {-1, 0}},
                                       {{}, {-1, 0}},
                                       {{1, 0}, {-1, 0}},
                                       {{1, 0}, {}},
                                       {{1, 0}, {1, 0}},
                                       {{}, {1, 0}},
                                       {{-1, 0}, {1, 0}},
                                       {{-1, 0}, {}}}};
    const auto nearest = [](int delta) -> std::optional<int> {
        for (int k = -1; k <= 1; ++k)
            if (std::abs(delta - 8 * k) < 4)
                return k;
        return std::nullopt;
    };
    std::array<bool, 5> seen{};
    for (int a = -3; a <= 4; ++a)
        for (int b = -3; b <= 4; ++b)
            for (int c = -3; c <= 4; ++c)
                for (int d = -3; d <= 4; ++d) {
                    CAPTURE(a, b, c, d);
                    auto at = [&](int t) { return z.at(static_cast<std::size_t>(t + 3)); };
                    const auto duration = compare_duration_loop({at(a), at(b)}, {at(c), at(d)});
                    auto left = nearest(a - c), right = nearest(b - d), before = nearest(b - a),
                         after = nearest(d - c);
                    if (left && right && before && after) {
                        REQUIRE(duration);
                        REQUIRE(duration->coarse_speed == *left);
                        REQUIRE(duration->fine_speed == *right);
                        REQUIRE(duration->parent_refinement == *before);
                        REQUIRE(duration->child_refinement == *after);
                        REQUIRE(duration->mismatch == *after - *before + *right - *left);
                    } else {
                        REQUIRE_FALSE(duration);
                        REQUIRE(duration.error().code == Code::EigenCoverageUnresolved);
                    }
                    const auto loop = compare_phase_loop({at(a), at(b)}, {at(c), at(d)});
                    auto kc = nearest(a - c), kf = nearest(b - d), p = nearest(2 * b - a),
                         q = nearest(2 * d - c);
                    if (!kc || !kf || !p || !q) {
                        REQUIRE_FALSE(loop);
                        REQUIRE(loop.error().code == Code::EigenCoverageUnresolved);
                        continue;
                    }
                    REQUIRE(loop);
                    REQUIRE(loop->coarse_speed == *kc);
                    REQUIRE(loop->fine_speed == *kf);
                    REQUIRE(loop->parent_refinement == *p);
                    REQUIRE(loop->child_refinement == *q);
                    const int direct = c + 8 * (*p + *kc);
                    const int refined = c + 8 * (*q + 2 * *kf);
                    REQUIRE(8 * loop->mismatch == refined - direct);
                    seen.at(static_cast<std::size_t>(loop->mismatch + 2)) = true;
                }
    // Eighth turns cannot reach either extreme without an antipodal tie.
    // The angle of 1+2i lies strictly between pi/4 and pi/2.
    for (int sign : {-1, 1}) {
        const double t = sign;
        const Multiplier a{{-1, 0}, {-t, 0}}, b{{1, 0}, {}}, c{{1, 0}, {2 * t, 0}},
            d{{-1, 0}, {t, 0}};
        const auto loop = compare_phase_loop({a, b}, {c, d});
        REQUIRE(loop);
        REQUIRE(loop->coarse_speed == -sign);
        REQUIRE(loop->fine_speed == 0);
        REQUIRE(loop->parent_refinement == 0);
        REQUIRE(loop->child_refinement == sign);
        REQUIRE(loop->mismatch == 2 * sign);
        seen.at(static_cast<std::size_t>(loop->mismatch + 2)) = true;
    }
    for (bool hit : seen)
        REQUIRE(hit);
}
TEST_CASE("Phase lift across speed retains the low word at an antipode", "[J1-D07][N4-08]") {
    const Multiplier cut{{-1, 0}, {}}, up{{}, {1, 0}}, down{{}, {-1, 0}};
    const StepMultipliers parent{cut, up};
    for (double sign : {-1., 1.}) {
        const Multiplier child{{0, sign * 0x1p-90}, {-1, 0}};
        const auto loop = compare_phase_loop(parent, {cut, child});
        REQUIRE(loop);
        REQUIRE(loop->fine_speed == (sign > 0 ? 0 : 1));
        REQUIRE(loop->mismatch == (sign > 0 ? -1 : 1));
    }
    for (auto point :
         {StepMultipliers{cut, down}, StepMultipliers{{}, up}, StepMultipliers{cut, {}}}) {
        const auto r = compare_phase_loop(parent, point);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::EigenCoverageUnresolved);
    }
    auto invalid = parent;
    invalid.coarse.imag.lo = std::numeric_limits<double>::infinity();
    const auto bad = compare_phase_loop(invalid, parent);
    REQUIRE_FALSE(bad);
    REQUIRE(bad.error().code == Code::Nonfinite);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = compare_phase_loop(parent, parent, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
} // namespace
