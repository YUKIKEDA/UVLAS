#include "numeric/known_spectrum.hpp"
#include "numeric/mass_mac.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace {
using namespace uvlas::numeric;
using Known = std::vector<Multiplier>;
using Sample = std::vector<SearchRoot>;
constexpr Association exact{1, 0, 0};
constexpr SearchLimits limits{128, 10'000'000};
Multiplier root(double re, double im = 0) {
    return {{re, 0}, {im, 0}};
}
SearchRoot value(double re, double im = 0) {
    return {root(re, im), std::nullopt};
}
void rejects(const Known& known, const Sample& found, Code expected, Association policy = exact,
             SearchLimits quota = limits, const std::stop_token& stop = {}) {
    const auto r = compare_known_spectrum(known, found, policy, quota, stop);
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == expected);
}

TEST_CASE("Known step map distinguishes static and oscillatory roots through a frequency crossing",
          "[eigen][EIG-04][J1-D07]") {
    // Two independent real rotation-dilation blocks [[a,-b],[b,a]]
    // and scalar blocks for a +1 crossing, a negative root and a zero.
    // The characteristic polynomials are (x-a)^2+b^2. At the centre,
    // both oscillatory blocks have the same two roots.
    for (const int step : {-1, 0, 1}) {
        CAPTURE(step);
        const double a = 0.5;
        const double b = 0.5 + step * 0.125, c = 0.5 - step * 0.125;
        const double z = 1 + step * 0.125;
        const Known expected{root(a, b), root(a, -b), root(a, c), root(a, -c),
                             root(z),    root(-1),    root(0)};
        Sample sample{value(-1),   value(a, -c), value(a, b), value(0),
                      value(a, c), value(a, -b), value(z)};
        sample[0].growth = Growth{0, 0};
        sample[6].growth = Growth{std::log(z), 0.001};
        const auto r = compare_known_spectrum(expected, sample, exact, limits);
        REQUIRE(r);
        REQUIRE(r->groups.size() == (step == 0 ? 5 : 7));
        REQUIRE(r->diagnostics[0].kind == RootKind::NegativeReal);
        REQUIRE_FALSE(r->diagnostics[0].at_static_boundary);
        REQUIRE(r->diagnostics[1].kind == RootKind::Oscillatory);
        REQUIRE(r->diagnostics[3].kind == RootKind::Zero);
        REQUIRE(r->diagnostics[6].kind == RootKind::PositiveReal);
        REQUIRE(r->diagnostics[6].at_static_boundary == (step == 0));
        const auto sign = step < 0   ? GrowthSign::Decaying
                          : step > 0 ? GrowthSign::Growing
                                     : GrowthSign::Unresolved;
        REQUIRE(r->diagnostics[6].growth == sign);
        if (step == 0) {
            REQUIRE(r->groups[0].reference == std::vector<std::size_t>{0, 2});
            REQUIRE(r->groups[0].observed == std::vector<std::size_t>{2, 4});
        } else {
            REQUIRE(r->groups[0].observed == std::vector<std::size_t>{2});
        }
        sample[6].growth = Growth{std::log(z), std::abs(std::log(z))};
        const auto uncertain = compare_known_spectrum(expected, sample, exact, limits);
        REQUIRE(uncertain);
        REQUIRE(uncertain->diagnostics[6].growth == GrowthSign::Unresolved);
        sample.pop_back();
        rejects(expected, sample, Code::EigenCoverageUnresolved);
    }
}
TEST_CASE("All interchangeable associations agree with exhaustive permutations",
          "[eigen][EIG-04][N4-07]") {
    // Independent oracle: enumerate the 24 bijections under integer
    // distances. A one-way edge must not create a cluster.
    const std::array<int, 4> reference{2, 1, 4, 6};
    Known known;
    for (const int x : reference)
        known.push_back(root(x));
    for (const auto& search : std::array<std::array<int, 4>, 5>{
             {{1, 3, 4, 6}, {1, 2, 4, 6}, {1, 1, 1, 4}, {1, 3, 5, 5}, {2, 3, 5, 6}}}) {
        Sample observed;
        for (const int x : search)
            observed.push_back(value(x));
        for (const int width : {0, 1, 2, 4}) {
            std::array<std::array<bool, 4>, 4> possible{};
            std::array<std::size_t, 4> order{0, 1, 2, 3};
            bool matched = false;
            do {
                bool ok = true;
                for (std::size_t i = 0; i < 4; ++i)
                    if (std::abs(reference[i] - search[order[i]]) > width)
                        ok = false;
                if (ok) {
                    matched = true;
                    for (std::size_t i = 0; i < 4; ++i)
                        possible[i][order[i]] = true;
                }
            } while (std::next_permutation(order.begin(), order.end()));
            const auto report =
                compare_known_spectrum(known, observed, {1, static_cast<double>(width), 0}, limits);
            REQUIRE(report.has_value() == matched);
            if (!matched) {
                REQUIRE(report.error().code == Code::EigenCoverageUnresolved);
                continue;
            }
            std::array<bool, 4> seen{};
            for (const auto& group : report->groups) {
                REQUIRE(group.reference.size() == group.observed.size());
                for (const auto i : group.reference) {
                    REQUIRE_FALSE(seen.at(i));
                    seen.at(i) = true;
                    const auto count = std::ranges::count(possible[i], true);
                    REQUIRE((group.reference.size() == 1) == (count == 1));
                    for (unsigned j = 0; j < 4; ++j)
                        if (possible[i][j])
                            REQUIRE(std::ranges::binary_search(group.observed, j));
                }
            }
            REQUIRE(std::ranges::count(seen, true) == 4);
        }
    }
}
TEST_CASE("Association keeps both words and uses the specified dimensionless window",
          "[eigen][EIG-02][EIG-04]") {
    const Multiplier perturbed{{1, 0x1p-80}, {0, 0}};
    const Sample sample{{perturbed, Growth{0x1p-80, 0}}};
    rejects({root(1)}, sample, Code::EigenCoverageUnresolved);
    const auto r = compare_known_spectrum(Known{root(1)}, sample, {2, 0x1p-81, 0}, limits);
    REQUIRE(r);
    REQUIRE_FALSE(r->diagnostics.front().at_static_boundary);
    REQUIRE(r->diagnostics.front().growth == GrowthSign::Growing);
    const Known pair{root(3, 4), root(3, -4)};
    // distance 1.5, equal to scale*a + b*max(norm) = 2*.125 + .25*5
    const Sample close{value(1.5, -4), value(1.5, 4)};
    REQUIRE(compare_known_spectrum(pair, close, {2, 0.125, 0.25}, limits));
    rejects(pair, close, Code::EigenCoverageUnresolved, {2, std::nextafter(0.125, 0.0), 0.25});
    rejects(pair, {value(3, 4), value(3, 4)}, Code::EigenCoverageUnresolved, {1, 10, 0});
    rejects({root(1, 1), root(1, -1), root(1, 1), root(1, -1)},
            {value(1, 1), value(1, -1), value(1, 1), value(1, -2)}, Code::EigenCoverageUnresolved);
    rejects({root(1), root(1), root(2)}, {value(1), value(2), value(2)},
            Code::EigenCoverageUnresolved);
    rejects({root(1, 1)}, {value(1, 1)}, Code::InvalidInput);
}
TEST_CASE("A partial search cannot establish coverage of a known spectrum",
          "[eigen][EIG-10][N4-07]") {
    Known known;
    Sample found;
    for (int i = 96; i > 0; --i) {
        known.push_back(root(i));
        if (i >= 73)
            found.push_back(value(i));
    }
    rejects(known, found, Code::EigenCoverageUnresolved);
    for (int i = 1; i <= 72; ++i)
        found.push_back(value(i));
    const auto report = compare_known_spectrum(known, found, exact, limits);
    REQUIRE(report);
    REQUIRE(report->groups.size() == 96);
    for (std::size_t i = 0; i < 96; ++i)
        REQUIRE(report->groups.at(i).observed.front() == (i < 24 ? i : 119 - i));
    known[0] = root(0);
    found[0] = value(0);
    REQUIRE(report->reference[0].real.hi == 96);
    REQUIRE(report->observed[0].value.real.hi == 96);
}
TEST_CASE("Known spectrum checks budgets and invalid evidence", "[eigen][EIG-11][EIG-12]") {
    const Known known{root(2)};
    const Sample sample{value(2)};
    const auto report = compare_known_spectrum(known, sample, exact, limits);
    REQUIRE(report);
    const auto actions = report->actions;
    REQUIRE(compare_known_spectrum(known, sample, exact, {1, actions}));
    REQUIRE(compare_known_spectrum({}, {}, exact, {0, 0}));
    rejects(known, sample, Code::ResourceExceeded, exact, {0, actions});
    rejects(known, sample, Code::ResourceExceeded, exact, {1, actions - 1});
    std::stop_source cancelled;
    cancelled.request_stop();
    rejects(known, sample, Code::Cancelled, exact, limits, cancelled.get_token());
    rejects(known, sample, Code::InvalidInput, {0, 0, 0});
    rejects(known, sample, Code::InvalidInput, {1, 0, -1});
    rejects(known, {value(std::numeric_limits<double>::infinity())}, Code::Nonfinite);
    rejects(known, {{root(2), Growth{1, -1}}}, Code::InvalidInput);
    rejects(known, {{root(2), Growth{-1, 0}}}, Code::PrecisionUnresolved);
    rejects({root(0)}, {{root(0), Growth{0, 1}}}, Code::InvalidInput);
}
TEST_CASE("Close oscillatory multipliers around +1 retain both signs and multiplicities",
          "[eigen][EIG-04][J1-D07]") {
    // Two rotating blocks approach the same frequency without coalescing.
    const Known known{root(1, 0.25), root(1, -0.25), root(1, 0.25 + 0x1p-45),
                      root(1, -0.25 - 0x1p-45)};
    Sample found;
    for (const auto& x : known)
        found.push_back({x, Growth{std::log(std::hypot(x.real.hi, x.imag.hi)), 1e-8}});
    const auto grouped = compare_known_spectrum(known, found, {1, 0x1p-44, 0}, limits);
    REQUIRE(grouped);
    REQUIRE(grouped->groups.size() == 2);
    for (const auto& d : grouped->diagnostics) {
        REQUIRE(d.kind == RootKind::Oscillatory);
        REQUIRE_FALSE(d.at_static_boundary);
        REQUIRE(d.growth == GrowthSign::Growing);
    }
    const auto resolved = compare_known_spectrum(known, found, exact, limits);
    REQUIRE(resolved);
    REQUIRE(resolved->groups.size() == 4);
    const Multiplier plus{{1, 0}, {0, 0x1p-100}}, minus{{1, 0}, {0, -0x1p-100}};
    const Sample tiny{{plus, std::nullopt}, {minus, std::nullopt}};
    const auto result = compare_known_spectrum(Known{plus, minus}, tiny, exact, limits);
    REQUIRE(result);
    REQUIRE(result->diagnostics[0].kind == RootKind::Oscillatory);
    REQUIRE_FALSE(result->diagnostics[0].at_static_boundary);
    rejects({plus, minus}, {value(1), value(1)}, Code::EigenCoverageUnresolved, {1, 1, 0});
}
TEST_CASE("Common material mass MAC follows shapes through frequency crossings",
          "[J1-D08][CS-02]") {
    using Q = boost::multiprecision::cpp_rational;
    std::array<WordPair, 2> mass{{{3, 0}, {1, 0}}};
    Known a{root(1), root(0, 1)}, b{root(1), root(0, -3)};
    Known x{root(0, -2), root(-6)}, y{root(0, 4), root(-4)};
    std::array<ModeSamples, 2> from{{{9, a}, {9, b}}}, to{{{9, x}, {9, y}}};
    auto run = [&](const Q& threshold, SearchLimits cap = limits, std::stop_token token = {}) {
        return mass_mac_groups(from, to, 9, mass, threshold, cap, token);
    };
    SECTION("complex phase, scale and order do not identify the mode") {
        auto match = run(1);
        REQUIRE(match);
        REQUIRE(match->size() == 2);
        for (const auto& g : *match) {
            REQUIRE(g.reference.size() == 1);
            REQUIRE(g.observed.size() == 1);
            REQUIRE(g.observed[0] == 1 - g.reference[0]);
        }
    }
    SECTION("an ambiguous rotation is a group, not two arbitrary labels") {
        x = {root(1), root(0)};
        y = {root(0), root(1)};
        auto match = run(Q(1, 4));
        REQUIRE(match);
        REQUIRE(match->size() == 1);
        REQUIRE(match->front().reference.size() == 2);
        REQUIRE(match->front().observed.size() == 2);
        match = run(Q(1, 4) + Q(1, boost::multiprecision::cpp_int(1) << 100));
        REQUIRE(match);
        REQUIRE(match->size() == 2);
        REQUIRE(match->front().observed.front() == 0);
        REQUIRE_FALSE(run(Q(4, 5)));
        mass[0].lo = -0x1p-80;
        REQUIRE_FALSE(run(Q(3, 4)));
    }
    SECTION("reject stale layouts, zero modes, invalid masses and exhaustion") {
        auto reject = [](const auto& result, Code code) {
            REQUIRE_FALSE(result);
            REQUIRE(result.error().code == code);
        };
        std::stop_source cancelled;
        cancelled.request_stop();
        reject(run(1, limits, cancelled.get_token()), Code::Cancelled);
        reject(run(1, {2, 9}), Code::ResourceExceeded);
        reject(run(Q(11, 10)), Code::InvalidInput);
        to[1].layout = 10;
        reject(run(1), Code::StaleGeneration);
        to[1].layout = 9;
        mass[1].hi = 0;
        reject(run(1), Code::InvalidInput);
        mass[1].hi = 1;
        x = {root(0), root(0)};
        reject(run(1), Code::EigenCoverageUnresolved);
        x[0].imag.lo = std::numeric_limits<double>::infinity();
        reject(run(1), Code::Nonfinite);
    }
}
TEST_CASE("Consistent MAC retains off-diagonal inertia and exact complex phase",
          "[J1-D07][SH-D03][N4-06]") {
    using Q = boost::multiprecision::cpp_rational;
    using Field = std::array<MassField::Triple, 2>;
    // Independent SPD matrix [[2,1],[1,2]]: MAC(e0,e1)=1/4.
    Field zero{}, a{}, b{}, ma{}, mb{};
    a[0][0] = b[1][0] = 1;
    ma[0][0] = mb[1][0] = 2;
    ma[1][0] = mb[0][0] = 1;
    const std::array x{MassField{a, zero, ma, zero}}, y{MassField{zero, b, zero, mb}};
    const auto threshold = Q(1, 4);
    REQUIRE(mass_mac_groups(x, y, threshold, limits, 512));
    const auto fail = mass_mac_groups(x, y, threshold + Q(0x1p-110), limits, 512);
    REQUIRE_FALSE(fail);
    REQUIRE(fail.error().code == Code::EigenCoverageUnresolved);
    const std::array two{x[0], y[0]}, swapped{y[0], x[0]};
    auto matches = mass_mac_groups(two, swapped, 1, limits, 512);
    REQUIRE(matches);
    REQUIRE(matches->size() == 2);
    REQUIRE(matches->at(0).observed == std::vector<std::size_t>{1});
    REQUIRE(matches->at(1).observed == std::vector<std::size_t>{0});
    auto tied = mass_mac_groups(two, swapped, threshold, limits, 512);
    REQUIRE(tied);
    REQUIRE(tied->size() == 1);
    auto zero_mode =
        mass_mac_groups(x, std::array{MassField{zero, zero, zero, zero}}, 0, limits, 512);
    REQUIRE_FALSE(zero_mode);
    REQUIRE(zero_mode.error().code == Code::EigenCoverageUnresolved);
    auto narrow = mass_mac_groups(x, y, threshold, limits, 1);
    REQUIRE_FALSE(narrow);
    REQUIRE(narrow.error().code == Code::ResourceExceeded);
    auto short_run = mass_mac_groups(x, y, threshold, {1, 12}, 512);
    REQUIRE_FALSE(short_run);
    REQUIRE(short_run.error().code == Code::ResourceExceeded);
    auto small = mass_mac_groups(x, y, 1, limits, 2);
    REQUIRE_FALSE(small);
    REQUIRE(small.error().code == Code::ResourceExceeded);
    auto malformed = y;
    malformed[0].imag = malformed[0].imag.first(1);
    REQUIRE_FALSE(mass_mac_groups(x, malformed, threshold, limits, 512));
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = mass_mac_groups(x, y, threshold, limits, 512, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    mb[0][0] = 0;
    const auto broken = mass_mac_groups(x, y, threshold, limits, 512);
    REQUIRE_FALSE(broken);
    REQUIRE(broken.error().code == Code::InvalidInput);
}
} // namespace
