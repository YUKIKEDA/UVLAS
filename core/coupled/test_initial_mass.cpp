#include "coupled/initial_mass.hpp"
#include "structure/pg_test_cantilever.hpp"
namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
namespace init = uvlas::coupled::j1::initial;
TEST_CASE("The exact PG mass block recovers constrained physical acceleration",
          "[J1-D03][SH-D03]") {
    const auto p = make_plate(Q(1, 8));
    const auto id = p.chart.data().id;
    const DynamicPlate model{p.trial(), 3, Q(1, 2)};
    auto mass = take(init::assemble_mass(model, {4096, 0}, cap));
    const auto n = p.reference.size();
    PgValues a(n);
    p.mode(a, 0, 2, 2);
    auto f = take(plate_mass(model.trial, model.density, {id, a}, cap));
    uvlas::coupled::Vector x(mass.cartesian.rows()), y(x.size());
    for (std::size_t i = 0; i < n; ++i)
        for (unsigned k = 0; k < 3; ++k) {
            x[static_cast<Eigen::Index>(3 * i + k)] = a[i][k].convert_to<double>();
            y[static_cast<Eigen::Index>(3 * i + k)] = f[i][k].convert_to<double>();
        }
    REQUIRE((mass.cartesian.array() == mass.cartesian.transpose().array()).all());
    REQUIRE((mass.cartesian * x - y).norm() < 1e-12);
    REQUIRE((mass.constraint * x).norm() < 1e-12);
    REQUIRE(std::abs(x.dot(y) - .5) < 1e-12);
    const auto row = p.chart.data().pivots.front().original;
    for (const auto& term : p.chart.equations().data().entries(row))
        f[term.column][0] += term.weight;
    auto changed = model;
    changed.density *= 2;
    const auto wrong = init::equilibrate(changed, std::move(mass), {id, f}, cap);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::StaleGeneration);
    const auto actual = take(init::equilibrate(model, std::move(mass), {id, f}, cap));
    REQUIRE(actual == a);
    REQUIRE_FALSE(init::assemble_mass(model, {1, 0}, cap));
}
} // namespace
