#include "structure/pg_initial.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <algorithm>
namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::cantilever_test;
using Cells = std::vector<PgCellField>;
using Rows = std::map<PgRow, PgTriple>;
Rows reconstruct(const PgTransform& t, const PgValues& q) {
    Rows result;
    REQUIRE(q.size() == t.basis().selected.size());
    for (unsigned j = 0; j < q.size(); ++j) {
        if (q[j] == PgTriple{})
            continue;
        for (const auto& term : take(t.column(j))) {
            auto& entry = result[t.basis().rows.at(term.column)];
            for (unsigned k = 0; k < 3; ++k)
                entry[k] += term.weight * q[j][k];
        }
    }
    std::erase_if(result, [](const auto& entry) { return entry.second == PgTriple{}; });
    return result;
}
TEST_CASE("Exact PG recovery checks every half-cell, field and independent velocity",
          "[FD-08][IO4-06]") {
    const auto plate = make_plate(Q(1, 8));
    const auto& t = plate.t;
    PgPolynomialField d, v;
    d.r.push_back({{2, 0}, {0, 0, Q(1, 100)}});
    v.r.push_back({{2, 0}, {0, 0, Q(1, 50)}});
    v.c.push_back({{1, 1}, {1, 0, 0}});
    v.p.push_back({{0, 0}, {0, -3, 0}});
    const auto result = take(initial_increment(t, d, v, cap));
    Rows position, speed;
    Cells local;
    for (unsigned i = 0; i < 2; ++i)
        for (unsigned j = 0; j < 2; ++j) {
            const unsigned a = 2 * i + 1, b = 2 * j + 1;
            PgCellField c{i, j, {}};
            const std::array values{a * a, 2 * a, 1U};
            for (unsigned k = 0; k < 3; ++k) {
                const PgRow key{PgField::R, i, j, {k, 0}};
                position[key] = {0, 0, Q(values[k], 1600)};
                speed[key] = {0, 0, Q(values[k], 800)};
                c.field.r.push_back({{k, 0}, position[key]});
            }
            speed[{PgField::P, i, j, {0, 0}}] = {0, -3, 0};
            for (unsigned x = 0; x < 2; ++x)
                for (unsigned y = 0; y < 2; ++y)
                    speed[{PgField::C, i, j, {x, y}}] = {Q((x ? 1 : a) * (y ? 1 : b), 16), 0, 0};
            local.push_back(std::move(c));
        }
    REQUIRE(reconstruct(t, result.displacement) == position);
    REQUIRE(reconstruct(t, result.velocity) == speed);
    std::ranges::reverse(local);
    auto direct = take(initial_increment(t, local, PgPolynomialField{}, cap));
    REQUIRE(direct.displacement == result.displacement);
    REQUIRE(direct.velocity == PgValues(result.velocity.size()));
    auto refuse = [&](const PgInitialField& in, Code code = Code::InvalidInput,
                      PgTraceLimits budget = cap) {
        auto rejected = initial_increment(t, in, v, budget);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == code);
    };
    auto invalid = d;
    invalid.c.push_back({{2, 0}, {1, 0, 0}});
    refuse(invalid);
    invalid = d;
    invalid.r.push_back(d.r.front());
    refuse(invalid);
    invalid = d;
    invalid.p.push_back({{22, 0}, {}});
    refuse(invalid);
    auto altered = local;
    altered[0].field.r[0].value[0] += Q(1, boost::multiprecision::cpp_int(1) << 200);
    refuse(altered);
    altered = local;
    altered[1] = altered[2];
    refuse(altered);
    altered.pop_back();
    refuse(altered);
    local.pop_back();
    refuse(local);
    for (auto member : {&PgTraceLimits::rows, &PgTraceLimits::integer_bits,
                        &PgTraceLimits::nonzeros, &PgTraceLimits::actions, &PgTraceLimits::bytes}) {
        auto small = cap;
        small.*member = 1;
        refuse(d, Code::ResourceExceeded, small);
    }
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = initial_increment(t, d, v, cap, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    REQUIRE(take(initial_increment(t, d, v, cap)).displacement == result.displacement);
}
} // namespace
