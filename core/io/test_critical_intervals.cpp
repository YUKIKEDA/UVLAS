#include "io/critical_intervals.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <numbers>

namespace {
using namespace uvlas::numeric;
using namespace uvlas::io;
using Q = boost::multiprecision::cpp_rational;
constexpr FlutterQueueLimits limits{4096, 64, 32};
using Basis = std::array<std::array<Multiplier, 2>, 2>;
// The two exact oscillators have displacement axes R(0.03 U)e_j.
// Supply the positive-frequency representatives of the conjugate pairs.
std::vector<GrowthPoint> scan(std::initializer_list<int> speeds) {
    std::vector<GrowthPoint> points;
    Basis prior{};
    std::uint64_t k = 0;
    for (int speed : speeds) {
        const double u = speed;
        const double c = std::cos(.03 * u), s = std::sin(.03 * u);
        Basis current{};
        FlutterTrial trial{{}, {}, Q(1) / 50, 1, k + 1, k, {}, speed};
        if (k)
            trial.from = points.back().trial.speed;
        GrowthPoint point{trial, {}, {}};
        for (int j : {0, 1}) {
            const bool a = (j == 0) == (speed <= 10); // sort by increasing frequency
            const double g = a ? .03 * (u - 10) : .05 * (u - 14);
            const double f = a ? 1 + .03 * u : 2 - .07 * u;
            const double phase = 2 * std::numbers::pi * f / 50;
            const double radius = std::exp(g / 50);
            auto rates = multiplier_rates(
                {{radius * std::cos(phase), 0}, {radius * std::sin(phase), 0}}, trial.step);
            REQUIRE(rates);
            point.roots.push_back({std::move(*rates), Q(1) / 10000, true});
            current[static_cast<std::size_t>(j)] = {Multiplier{{a ? c : -s, 0}, {}},
                                                    Multiplier{{a ? s : c, 0}, {}}};
        }
        if (k) {
            std::array<ModeSamples, 2> from{{{1, prior[0]}, {1, prior[1]}}},
                to{{{1, current[0]}, {1, current[1]}}};
            std::array<WordPair, 2> mass{{{1, 0}, {1, 0}}};
            const auto groups = mass_mac_groups(from, to, 1, mass, Q(9) / 10, {2, 1000000});
            REQUIRE(groups);
            for (const auto& group : *groups)
                point.from_parent.push_back({group, AngleDecision::Within, true});
        }
        prior = current;
        points.push_back(std::move(point));
        ++k;
    }
    return points;
}
TEST_CASE("Frequency reversal retains both signed crossings without promoting neutral samples",
          "[eigen][J1-D07][J1-D08]") {
    const auto coarse = critical_intervals(scan({6, 9, 12, 15, 18}), limits);
    REQUIRE(coarse);
    REQUIRE_FALSE(coarse->interrupted);
    REQUIRE(coarse->intervals.size() == 2);
    const auto fine = critical_intervals(scan({6, 9, 10, 12, 14, 15, 18}), limits);
    REQUIRE(fine);
    REQUIRE(fine->signs[2][0] == GrowthSign::Unresolved);
    REQUIRE(fine->signs[4][0] == GrowthSign::Unresolved);
    REQUIRE(fine->intervals.size() == 2);
    for (const auto* result : {&*coarse, &*fine}) {
        const auto& [a, b] = result->intervals.front();
        REQUIRE(a.speed == 9);
        REQUIRE(b.speed == 12);
        REQUIRE(a.root == 0);
        REQUIRE(b.root == 1);
        const auto& [c, d] = result->intervals.back();
        REQUIRE(c.speed == 12);
        REQUIRE(d.speed == 15);
        REQUIRE(c.root == 0);
        REQUIRE(d.root == 0);
        for (const auto& range : result->intervals) {
            REQUIRE(range.lower.growth.upper < 0);
            REQUIRE(range.upper.growth.lower > 0);
        }
    }
}
TEST_CASE("A re-stabilized mode can give a second distinct crossing", "[eigen][J1-D08]") {
    auto points = scan({9, 12, 15, 18});
    // Restart the first oscillator's growth law after 12 m/s. The other
    // stays decaying. Leave the physical displacement correspondence intact.
    points[2].roots[1] = points[0].roots[0];
    points[3].roots[1] = points[1].roots[1];
    points[2].roots[0] = points[1].roots[0];
    points[3].roots[0] = points[1].roots[0];
    const auto first = critical_intervals(std::span(points).first(2), limits);
    const auto whole = critical_intervals(points, limits);
    REQUIRE(first);
    REQUIRE(whole);
    REQUIRE(first->intervals.size() == 1);
    REQUIRE(whole->intervals.size() == 2);
    REQUIRE(first->intervals.front() == whole->intervals.front());
    REQUIRE(whole->intervals.back().lower.speed == 15);
    REQUIRE(whole->intervals.back().upper.speed == 18);
    REQUIRE(whole->intervals.back().lower.root == 1);
    REQUIRE(whole->intervals.back().upper.root == 1);
}
TEST_CASE("Growth uncertainty and a broken association cannot manufacture an endpoint",
          "[eigen][J1-D08]") {
    auto points = scan({9, 12});
    const auto normal = critical_intervals(points, limits);
    REQUIRE(normal);
    REQUIRE(normal->intervals.size() == 1);
    auto& a = points.front().roots[0];
    auto& b = points.back().roots[1];
    auto& links = points.back().from_parent;
    SECTION("upper bound touches zero") {
        a.uncertainty = -a.rates.principal->growth.upper;
    }
    SECTION("lower bound touches zero") {
        b.uncertainty = b.rates.principal->growth.lower;
    }
    SECTION("missing uncertainty") {
        b.uncertainty.reset();
    }
    SECTION("ambiguous physical identity") {
        for (auto& link : links)
            link.confirmed = false;
    }
    SECTION("unresolved angle") {
        for (auto& link : links)
            link.angle = AngleDecision::Unresolved;
    }
    SECTION("cluster pass cannot identify individual members") {
        links = {{{{0, 1}, {0, 1}}, AngleDecision::Within, true}};
    }
    SECTION("unqualified mode") {
        a.eligible = false;
    }
    SECTION("real root") {
        b.rates.kind = RootKind::PositiveReal;
    }
    SECTION("crossing in reverse") {
        std::swap(a, b);
    }
    const auto result = critical_intervals(points, limits);
    REQUIRE(result);
    REQUIRE(result->intervals.empty());
    if (a.eligible && b.rates.kind == RootKind::Oscillatory &&
        (links.size() == 2 && links[0].confirmed && links[0].angle == AngleDecision::Within))
        REQUIRE_FALSE(result->interrupted);
    else
        REQUIRE(result->interrupted);
}
TEST_CASE("Critical scan validates predecessor, branch and input budgets", "[eigen][J1-D08]") {
    auto points = scan({9, 12});
    auto& next = points.back();
    auto budget = limits;
    std::stop_source stop;
    auto expected = Code::InvalidInput;
    SECTION("other Case") {
        next.trial.source[0] = 1;
    }
    SECTION("other policy") {
        next.trial.requirements[0] = 1;
    }
    SECTION("reused attempt") {
        next.trial.attempt = 1;
    }
    SECTION("other step") {
        next.trial.step = 1;
    }
    SECTION("other branch") {
        next.trial.branch = 9;
    }
    SECTION("other speed") {
        next.trial.from = 6;
    }
    SECTION("other parent") {
        next.trial.parent = 0;
    }
    SECTION("duplicate root") {
        next.from_parent[1] = next.from_parent[0];
    }
    SECTION("negative Ug") {
        next.roots[0].uncertainty = -1;
    }
    SECTION("observations") {
        budget.rows = 3;
        expected = Code::ResourceExceeded;
    }
    SECTION("bits") {
        budget.bits = 8;
        expected = Code::ResourceExceeded;
    }
    SECTION("points") {
        budget.trials = 1;
        expected = Code::ResourceExceeded;
    }
    SECTION("cancellation") {
        stop.request_stop();
        expected = Code::Cancelled;
    }
    const auto r = critical_intervals(points, budget, stop.get_token());
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == expected);
}
} // namespace
