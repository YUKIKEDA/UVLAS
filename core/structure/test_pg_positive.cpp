#include "structure/pg_positive.hpp"
#include "structure/pg_test_cantilever.hpp"

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
using plate_detail::Exponent;
using Poly = std::map<Exponent, Q>;
using IntPoly = std::map<Exponent, PlateInteger>;
auto check(const Poly& p, unsigned splits, PgTraceLimits limits = cap,
           const std::stop_token& stop = {}) {
    return trace_detail::attempt([&] {
        trace_detail::Work work{limits, stop};
        plate_detail::certify_det(p, splits, work);
        return splits;
    });
}
auto integer(const IntPoly& p, const Q& error, unsigned splits) {
    return trace_detail::attempt([&] {
        const std::stop_token stop;
        trace_detail::Work work{cap, stop};
        plate_detail::certify_det(p, error, splits, work);
        return splits;
    });
}
template <class T>
void rejects(const T& result, Code code) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
TEST_CASE("PG determinant distinguishes closed-cube zeros, interior folds and arithmetic overlap",
          "[pg][SH-D04][SH-D05][N4-04]") {
    for (unsigned axis = 0; axis < 3; ++axis) {
        CAPTURE(axis);
        Exponent e{}, d{};
        e[axis] = 1;
        d[axis] = 2;
        for (int sign : {-1, 1}) {
            // (u +/- 1/2)^2 + m. The endpoint and midpoint values are
            // strictly positive for all three m, even for a local fold.
            Poly p{{{}, Q(1, 4)}, {e, sign}, {d, 1}};
            rejects(check(p, 1), Code::PrecisionUnresolved);
            rejects(check(p, 2), Code::GeometryInvalid);
            p[{}] -= Q(1, 1024);
            rejects(check(p, 2), Code::GeometryInvalid);
            p[{}] += Q(1, 512);
            REQUIRE(take(check(p, 2)) == 0);
            rejects(check({{{}, 1}, {e, sign}}, 0), Code::GeometryInvalid);
            // Threshold is in units of the incoming integer polynomial, and
            // has to be scaled on every conversion and subdivision.
            const IntPoly grid{{{}, 257}, {e, 1024 * sign}, {d, 1024}};
            REQUIRE(take(integer(grid, Q(2, 3), 2)) == 0);
            rejects(integer(grid, 1, 2), Code::PrecisionUnresolved);
            rejects(integer(grid, Q(4, 3), 2), Code::PrecisionUnresolved);
        }
    }
    rejects(check({}, 0), Code::GeometryInvalid);
    rejects(integer({{{}, 0}}, 1, 2), Code::PrecisionUnresolved);
    rejects(integer({{{}, -1}}, 1, 0), Code::GeometryInvalid);
    rejects(integer({{{}, 1}}, -1, 0), Code::InvalidInput);
}
TEST_CASE("PG determinant covers mixed coordinates and refuses exhausted certificates",
          "[pg][SH-D04][SH-D05][N4-04]") {
    // (1+u/3)(1+v/5)((w-1/2)^2 + m) at rational precision.
    Poly p;
    for (unsigned i = 0; i <= 1; ++i)
        for (unsigned j = 0; j <= 1; ++j) {
            const Q scale(1, (i ? 3 : 1) * (j ? 5 : 1));
            p[{i, j, 0}] = scale * Q(257, 1024);
            p[{i, j, 1}] = -scale;
            p[{i, j, 2}] = scale;
        }
    REQUIRE(take(check(p, 20)) < 20);
    auto low = cap;
    low.bytes = 1;
    rejects(check(p, 20, low), Code::ResourceExceeded);
    low = cap;
    low.nonzeros = 11;
    rejects(check(p, 20, low), Code::ResourceExceeded);
    low = cap;
    low.actions = 15;
    rejects(check(p, 20, low), Code::ResourceExceeded);
    low = cap;
    low.integer_bits = 14;
    rejects(check(p, 20, low), Code::ResourceExceeded);
    std::stop_source cancel; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    cancel.request_stop();
    rejects(check(p, 20, cap, cancel.get_token()), Code::Cancelled);
    p[{}] -= Q(1, 512);
    rejects(check(p, 100), Code::GeometryInvalid);
}
TEST_CASE("PG original and projected actions certify every cell of a nonuniform trial",
          "[pg][SH-D04][SH-D05][N4-04]") {
    const auto p = make_plate(Q(1, 8));
    const auto id = p.chart.data().id;
    // dx/ds=(s-5/8)^2 + m. The last two cells each require a split
    // at 3/4 then 5/8. Both rows of cells share the same trial budget.
    auto field = [&](const Q& m) {
        auto x = p.reference;
        p.mode(x, 0, 0, Q(25, 64) + m - 1);
        p.mode(x, 19, 0, -Q(1, 4));
        p.mode(x, 20, 0);
        return p.free(x);
    };
    const Q margin(1, 65536);
    const auto positive = field(margin), negative = field(-margin);
    const PgValues v(positive.size());
    auto limits = plan;
    auto action = [&](const PgValues& q) {
        return plate_action(p.trial(), {id, q}, {id, v}, {}, limits);
    };
    limits.determinant_splits = 3;
    rejects(action(positive), Code::PrecisionUnresolved);
    limits.determinant_splits = 4;
    const auto exact = take(action(positive));
    REQUIRE(exact.energy > 0);
    rejects(action(negative), Code::GeometryInvalid);
    rejects(action(field(0)), Code::GeometryInvalid);
    const auto op = take(PlateStiffness::prepare(p.trial(), 192, limits));
    const auto result = take(op.assemble({id, positive}, cap));
    REQUIRE(abs(result.energy - exact.energy) <= result.energy_error);
    rejects(op.assemble({id, negative}, cap), Code::GeometryInvalid);
    const auto coarse = take(PlateStiffness::prepare(p.trial(), 192, plan));
    rejects(coarse.assemble({id, positive}, cap), Code::PrecisionUnresolved);
}
} // namespace
