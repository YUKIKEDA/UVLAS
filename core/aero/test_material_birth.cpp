#include "aero/material_birth.hpp"
#include "aero/test_wake_support.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <limits>

namespace {
using namespace uvlas::aero::wake_test;
using Rate = uvlas::aero::detail::Motion;
constexpr BirthLimits cap{4, 1e-18};
std::vector<Rate> rates() {
    std::vector<Rate> result;
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u, 2u}) {
            const double k = static_cast<double>(j);
            result.push_back(
                {node(w, 1, j), xyz(.25 * k, .125 * (k - 1), .125 * (w ? -1. : 1.) * (1 + k))});
        }
    return result;
}
struct Boundary {
    std::array<Vec, 6> x, fluid, surface;
    Ord step;
    Boundary(Ord t, const std::vector<Rate>& motion, bool free) : step(t) {
        for (Ord i = 0; i < 6; ++i) {
            const auto point = grid(t, i / 3, 1, i % 3);
            x[i] = to_vec(point);
            fluid[i] = free ? oracle(point, t) : to_vec(wind(t));
            surface[i] = to_vec(motion[i].direction);
        }
    }
    // Integrate in physical span order independently of the topological
    // owner order and of the product's analytic line primitives.
    template <unsigned N>
    Vec line(const Vec& p) const {
        Vec total = Vec::Zero();
        for (Ord i : {0u, 1u, 3u, 4u}) {
            const Vec edge = x[i + 1] - x[i];
            const Vec left = (fluid[i] - surface[i]).cross(edge);
            const Vec right = (fluid[i + 1] - surface[i + 1]).cross(edge);
            for (int k = 0; k < 3; ++k)
                total[k] += strength(step, i / 3, i % 3) *
                            boost::math::quadrature::gauss<double, N>::integrate(
                                [&](double s) {
                                    const Vec r = p - x[i] - s * edge;
                                    const Vec area = (1 - s) * left + s * right;
                                    const auto d = r.squaredNorm() + .5625;
                                    return ((d - 3 * .5625) * area[k] - 3 * r[k] * r.dot(area)) /
                                           (4 * std::numbers::pi * std::pow(d, 2.5));
                                },
                                0., 1.);
        }
        return total;
    }
    // Build the two actual newborn triangles at positive h. Only the
    // attached trace changes with h. The old material trace stays frozen.
    Vec strip(const Vec& p, double h, double gamma_rate) const {
        Vec total = Vec::Zero();
        for (Ord i : {0u, 1u, 3u, 4u}) {
            const Vec a = x[i] + h * surface[i], b = x[i + 1] + h * surface[i + 1];
            const Vec c = x[i + 1] + h * fluid[i + 1], d = x[i] + h * fluid[i];
            const double old = strength(step, i / 3, i % 3), fresh = old + h * gamma_rate;
            total += integral<32>(p, a, c, b, fresh, old, fresh);
            total += integral<32>(p, a, d, c, fresh, old, old);
        }
        return total;
    }
};
Vec read(const WakeGrowth& state, Position point, const std::vector<Rate>& motion) {
    INFO("epoch " << state.epoch().value << " front " << state.front().size() << " converged "
                  << state.transport_converged() << " motion " << motion.size());
    const auto result = material_birth_rate(state, point, motion, cap);
    if (!result)
        FAIL("birth rate " << static_cast<int>(result.error().code));
    return {center((*result)[0]), center((*result)[1]), center((*result)[2])};
}
TEST_CASE("The newborn edge follows the signed current TE trace through two material strips",
          "[J1-D03][UW-D03][UW-D04]") {
    const auto motion = rates();
    const Boundary ref(2, motion, false);
    const auto query = xyz(.875, 1.25, .125);
    const auto p = to_vec(query);
    const auto line = ref.line<48>(p);
    // N4-05 small-system reference check.
    REQUIRE((line - ref.line<32>(p)).norm() < 1e-12);
    REQUIRE(line.norm() > 1e-3);
    for (const bool reverse : {false, true}) {
        const auto s = value(WakeGrowth::start(model(), Frame(0, reverse).input(), budget));
        const auto one = value(s->trial(Frame(1, reverse).input(), proposal(1), budget));
        const auto two = value(one->trial(Frame(2, reverse).input(), proposal(2), budget));
        const auto rate = read(*two, query, motion);
        REQUIRE((rate - line).norm() < 1e-12);
        for (double derivative : {-.75, 1.25}) {
            // J1-D03 weak right derivative check, same order window as
            // rd/coupled/j1/experiments/check_material_birth_derivative.py.
            const auto error = [&](double h) {
                return ((4 * ref.strip(p, h / 2, derivative) - ref.strip(p, h, derivative)) / h -
                        rate)
                    .norm();
            };
            const auto coarse = error(.0005), fine = error(.00025);
            CAPTURE(reverse, derivative, coarse, fine);
            REQUIRE(fine < 1e-6);
            REQUIRE(std::log2(coarse / fine) > 1.7);
            REQUIRE(std::log2(coarse / fine) < 2.3);
        }
        for (Ord e = 0; e < 2; ++e) {
            for (Ord i = 0; i < 6; ++i) {
                const Material expected{node(i / 3, 1, i % 3), {e}};
                REQUIRE(two->rows()[6 * e + i].id == expected);
            }
            for (Ord j = 0; j < 4; ++j) {
                const auto& band = two->bands()[4 * e + j];
                REQUIRE(band.epoch.value == e);
                REQUIRE(band.mu.hi == (reverse && j >= 2 ? -1 : 1) * strength(e, j / 2, j % 2));
            }
        }
    }
}
TEST_CASE("Detachment includes induced velocity even at a regularized TE target",
          "[J1-D03][UW-D03]") {
    Frame frame(0);
    const auto start = value(WakeGrowth::start(model(Transport::Free), frame.input(), budget));
    const auto motion = rates();
    const Boundary free(0, motion, true), prescribed(0, motion, false);
    const auto target = grid(0, 1, 1, 1);
    const auto exact = free.line<48>(to_vec(target));
    REQUIRE((exact - prescribed.line<48>(to_vec(target))).norm() > 1e-5);
    REQUIRE((exact - read(*start, target, motion)).norm() < 1e-12);
    const auto rejected = value(start->trial(Frame(1).input(), proposal(1), budget));
    auto trial = material_birth_rate(*rejected, target, motion, cap);
    REQUIRE_FALSE(trial);
    REQUIRE(trial.error().code == Code::NonlinearUnconverged);
}
TEST_CASE("A centered span recovers the closed integral including low words",
          "[J1-D03][UW-D03][N4-05]") {
    using Real = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<60>,
                                               boost::multiprecision::et_off>;
    Frame frame(0);
    for (auto& g : frame.gamma)
        g.gamma =
            g.face.value == 0 ? uvlas::numeric::WordPair{.25, 0x1p-70} : uvlas::numeric::WordPair{};
    const auto parent = value(WakeGrowth::start(model(), frame.input(), budget));
    auto motion = rates();
    for (auto& node_rate : motion) {
        node_rate.direction = xyz(.125, 0, 0);
        node_rate.direction[0].lo = 0x1p-80;
    }
    const auto result = material_birth_rate(*parent, xyz(1, .5, 0), motion, cap);
    REQUIRE(result);
    // R is collinear with the span. Integrate (s^2 - 2e^2)/(s^2+e^2)^(5/2)
    // over [-1/2,1/2] directly as -[s/d^(3/2) + s/(e^2 sqrt(d))].
    const Real e2 = Real(9) / 16, d = e2 + Real(1) / 4;
    const Real reference = -(Real(.25) + Real(0x1p-70)) * (Real(.875) - Real(0x1p-80)) *
                           (1 / d + 1 / e2) / (4 * boost::math::constants::pi<Real>() * sqrt(d));
    for (Ord i = 0; i < 3; ++i) {
        const auto& z = (*result)[i];
        const Real location = ldexp(Real(z.center.hi) + Real(z.center.lo), z.exponent);
        const Real radius = ldexp(Real(z.radius), z.exponent);
        const Real expected = i == 2 ? reference : Real(0);
        REQUIRE(abs(expected - location) <= radius);
        REQUIRE(2 * radius <= Real(1e-18));
    }
}
TEST_CASE("Birth rejection preserves the parent and co-motion has zero birth flux",
          "[J1-D03][UW-D03]") {
    const auto parent = value(WakeGrowth::start(model(), Frame(0).input(), budget));
    const auto point = xyz(.5, .5, .25);
    auto motion = rates();
    const auto first = read(*parent, point, motion);
    auto check = [&](Code expected, BirthLimits limits_in, Position p, std::stop_token stop = {}) {
        const auto result = material_birth_rate(*parent, p, motion, limits_in, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
    };
    check(Code::ResourceExceeded, {3, 1e-18}, point);
    check(Code::PrecisionUnresolved, {4, 0}, point);
    check(Code::InvalidInput, {4, -1}, point);
    check(Code::Nonfinite, cap, xyz(.5, std::numeric_limits<double>::infinity(), 0));
    std::stop_source interrupt;
    interrupt.request_stop();
    check(Code::Cancelled, cap, point, interrupt.get_token());
    std::swap(motion[0], motion[1]);
    check(Code::StaleGeneration, cap, point);
    motion.pop_back();
    check(Code::InvalidInput, cap, point);
    motion = rates();
    REQUIRE(read(*parent, point, motion) == first);
    for (auto& v : motion)
        v.direction = wind(0);
    REQUIRE(read(*parent, point, motion).isZero(0));
}
} // namespace
