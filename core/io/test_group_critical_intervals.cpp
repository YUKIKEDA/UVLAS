#include "io/critical_intervals.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>

namespace {
using namespace uvlas::numeric;
using namespace uvlas::io;
using Q = boost::multiprecision::cpp_rational;
constexpr FlutterQueueLimits limits{4096, 64, 32};
using Chain = std::vector<GrowthPoint>;
GrowthObservation mode(int g, int frequency) {
    return {{RootKind::Oscillatory, false,
             PrincipalRates{{Q(g) - Q(1, 8), Q(g) + Q(1, 8)}, {frequency, frequency}}},
            Q(1, 8),
            true};
}
GrowthLink group(std::vector<std::size_t> a, std::vector<std::size_t> b) {
    return {{std::move(a), std::move(b)}, AngleDecision::Within, true};
}
Chain chain(std::initializer_list<int> growth) {
    Chain points;
    for (auto g : growth) {
        const auto i = points.size();
        FlutterTrial trial{{}, {}, Q(1, 4), 1, 2 * i + 1, 0, {}, 6 + i};
        if (i) {
            trial.parent = points.back().trial.attempt;
            trial.from = points.back().trial.speed;
        }
        GrowthPoint p{trial, {mode(g, 1), mode(g, -1)}, {}};
        if (i)
            p.from_parent.push_back(group({1, 0}, {0, 1}));
        points.push_back(std::move(p));
    }
    return points;
}
void interrupted(const Chain& points) {
    auto scan = group_critical_intervals(points, limits);
    REQUIRE(scan);
    CHECK(scan->interrupted);
    CHECK(scan->intervals.empty());
}
void reject(const Result<GroupCriticalScan>& result, Code code) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
TEST_CASE("A group encloses every qualified member without resolving individual crossings",
          "[eigen][J1-D08]") {
    auto points = chain({-2, -1, 1, 2, -1, 1});
    points[1].roots[0] = mode(-2, 2);
    points[2].roots[1].uncertainty = Q(1, 4);
    auto scan = group_critical_intervals(points, limits);
    REQUIRE(scan);
    REQUIRE_FALSE(scan->interrupted);
    REQUIRE(scan->intervals.size() == 2);
    const GroupEndpoint a{3, {0, 1}, 7, {Q(-9, 4), Q(-3, 4)}}, b{5, {0, 1}, 8, {Q(5, 8), Q(11, 8)}};
    CHECK(scan->intervals[0].lower == a);
    CHECK(scan->intervals[0].upper == b);
    CHECK(scan->intervals[1].lower.speed == 10);
    CHECK(scan->intervals[1].upper.speed == 11);
    auto individual = critical_intervals(points, limits);
    REQUIRE(individual);
    CHECK(individual->interrupted);
    CHECK(individual->intervals.empty());
    for (auto& p : points) {
        std::ranges::reverse(p.roots);
        for (auto& e : p.from_parent)
            std::ranges::reverse(e.group.reference);
    }
    REQUIRE(group_critical_intervals(points, limits) == *scan);
    auto reverse = group_critical_intervals(chain({1, -1}), limits);
    REQUIRE(reverse);
    CHECK(reverse->intervals.empty());
}
TEST_CASE("Conjugate multipliers can cross as one set with either ordering",
          "[eigen][J1-D07][J1-D08]") {
    auto points = chain({-1, 1});
    // The radii of both members go from 1/2 to 2 as their local order flips.
    for (auto& p : points) {
        double y = p.trial.from ? -2. : .5;
        for (auto& root : p.roots) {
            auto rates = multiplier_rates({{}, {y, 0}}, p.trial.step);
            REQUIRE(rates);
            root.rates = *rates;
            y = -y;
        }
    }
    auto scan = group_critical_intervals(points, limits);
    REQUIRE(scan);
    REQUIRE(scan->intervals.size() == 1);
    CHECK(scan->intervals.front().lower.growth.upper < -2);
    CHECK(scan->intervals.front().upper.growth.lower > 2);
}
TEST_CASE("Each group member needs its own eligibility and strict growth enclosure",
          "[eigen][J1-D08]") {
    const auto original = chain({-1, 1});
    for (auto i : {0U, 1U})
        for (auto j : {0U, 1U}) {
            CAPTURE(i, j);
            auto p = original;
            auto& m = p[i].roots[j];
            m.eligible = false;
            interrupted(p);
            m.eligible = true;
            m.uncertainty.reset();
            interrupted(p);
            m.uncertainty = Q(7, 8);
            interrupted(p);
            m = original[1 - i].roots[j];
            interrupted(p);
            m = original[i].roots[j];
            m.rates.kind = RootKind::NegativeReal;
            interrupted(p);
            m.uncertainty = -1;
            reject(group_critical_intervals(p, limits), Code::InvalidInput);
        }
    interrupted(chain({-1, 0, 1}));
    for (auto angle : {AngleDecision::RankDeficient, AngleDecision::Unresolved,
                       AngleDecision::Exceeds, AngleDecision::Within}) {
        auto p = original;
        auto& edge = p[1].from_parent[0];
        edge.angle = angle;
        edge.confirmed = angle != AngleDecision::Within;
        interrupted(p);
    }
}
TEST_CASE("Incoming and outgoing sets must agree through permutations, splits and mergers",
          "[eigen][J1-D08]") {
    auto p = chain({-1, -1, 1});
    for (auto& point : p) {
        point.roots.push_back(mode(-2, 3));
        point.roots.push_back(mode(-2, -3));
    }
    std::swap(p[1].roots[1], p[1].roots[2]);
    p[1].from_parent = {group({0, 1}, {2, 0}), group({2, 3}, {1, 3})};
    p[2].from_parent = {group({3, 1}, {3, 2}), group({0, 2}, {1, 0})};
    auto scan = group_critical_intervals(p, limits);
    REQUIRE(scan);
    REQUIRE_FALSE(scan->interrupted);
    REQUIRE(scan->intervals.size() == 1);
    CHECK(scan->intervals[0].lower.members == std::vector<std::size_t>{0, 2});
    CHECK(scan->intervals[0].upper.members == std::vector<std::size_t>{0, 1});
    const auto all = group({0, 1, 2, 3}, {3, 2, 1, 0});
    for (auto& r : p[2].roots)
        r = mode(1, 1);
    auto split = p;
    split[1].from_parent = {all};
    interrupted(split);
    auto merge = p;
    merge[2].from_parent = {all};
    interrupted(merge);
    auto missing = p;
    missing[1].from_parent.clear();
    interrupted(missing);
    p[2].from_parent = {group({0, 1}, {0, 1}), group({2, 3}, {2, 3})};
    interrupted(p);
    p[2].from_parent = {group({0, 2}, {0, 1, 2}), group({1, 3}, {3})};
    interrupted(p);
    p[2].from_parent[0].group.observed.push_back(3);
    reject(group_critical_intervals(p, limits), Code::InvalidInput);
}
TEST_CASE("Replay recomputes group evidence at every cut and rejects stale inputs",
          "[eigen][J1-D08]") {
    auto p = chain({-2, -1, 1, -1, 1});
    p[3].from_parent[0].confirmed = false;
    const auto full = group_critical_intervals(p, limits);
    REQUIRE(full);
    REQUIRE(full->interrupted);
    REQUIRE_FALSE(full->intervals.empty());
    for (std::size_t i = 1; i <= p.size(); ++i) {
        auto saved = std::span<const GrowthPoint>(p).first(i);
        auto prefix = group_critical_intervals(saved, limits);
        REQUIRE(prefix);
        REQUIRE(resume_group_critical_intervals(p, saved, *prefix, limits) == *full);
    }
    auto stale = p;
    stale[3].from_parent[0].confirmed = true;
    reject(resume_group_critical_intervals(p, stale, *full, limits), Code::CheckpointCorrupt);
    stale = p;
    stale[0].roots[1].uncertainty = 0;
    reject(resume_group_critical_intervals(p, stale, *full, limits), Code::CheckpointCorrupt);
    auto bad = *full;
    bad.intervals[0].lower.members.pop_back();
    reject(resume_group_critical_intervals(p, p, bad, limits), Code::CheckpointCorrupt);
    bad = *full;
    bad.intervals[0].upper.growth.lower = 0;
    reject(resume_group_critical_intervals(p, p, bad, limits), Code::CheckpointCorrupt);
    reject(group_critical_intervals(p, {4096, 9, 5}), Code::ResourceExceeded);
    reject(group_critical_intervals(p, {4096, 10, 4}), Code::ResourceExceeded);
    reject(group_critical_intervals(p, {4, 10, 5}), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(group_critical_intervals(p, limits, stop.get_token()), Code::Cancelled);
    p[2].trial.parent = 1;
    reject(group_critical_intervals(p, limits), Code::InvalidInput);
}
} // namespace
