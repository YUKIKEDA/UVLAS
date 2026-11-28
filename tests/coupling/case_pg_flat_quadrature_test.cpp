#include "../io/reference_declarations_fixture.hpp"
#include "../structure/pg_partition_test_support.hpp"
#include "coupling/case_pg_flat_quadrature.hpp"
#include "structure/exact_polynomial_detail.hpp"

#include <boost/multiprecision/cpp_int.hpp>
#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas;
namespace fixture = test::declaration_fixture;
namespace pg = structure;
using coupling::detail::CasePgFlatQuadrature;
using coupling::detail::CasePgFlatQuadratureView;
using Q = boost::multiprecision::cpp_rational;
using Z = boost::multiprecision::cpp_int;

pg::PgReferenceLimits limits() {
    auto exact = partition_test::exact_limits();
    exact.maximum_value_bits = 16'384;
    exact.maximum_work_bits = 65'536;
    return {exact, 200'000, 256, {}};
}

fixture::JsonToken case_with_rules() {
    auto input = fixture::root("structural_static");
    input.field("numerics").field("quadrature").set("structure", fixture::json(R"({
            "kind":"active",
            "surface_degree":36,
            "thickness_points":9,
            "independent_surface_degree":37,
            "independent_thickness_points":10,
            "absolute":1e-12,
            "relative":1e-12,
            "maximum_subdivisions":10
        })"));
    return input;
}

io::SiCase si(const fixture::JsonToken& input, core::ResourcePlan& memory) {
    const auto checked = fixture::checked(input);
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> quotas{};
    quotas.fill(fixture::budget);
    const io::SiLimits caps{quotas, limits().algebra};
    const auto catalog = fixture::take(io::make_si_catalog(checked, caps, memory, nullptr));
    std::vector<io::SiRequirementRow> requirements;
    for (std::uint64_t i = 0; i < fixture::take(catalog.size()); ++i) {
        const auto entry = fixture::take(catalog.entry(i));
        requirements.push_back({entry.key,
                                {io::SiDecimalInput{"1"}, entry.recipe.dimensions},
                                io::SiDecimalInput{"1e-25"},
                                io::SiDecimalInput{"1e-25"}});
    }
    const auto request =
        fixture::take(io::make_si_request(catalog, requirements, caps, memory, nullptr));
    return fixture::take(io::convert_case_to_si(checked, catalog, request, caps, memory, nullptr));
}

Q exact(const pg::ExactRational& value) {
    const auto& backend = pg::detail::ExactFactory::value(value).backend();
    return {Z{backend.num()}, Z{backend.denom()}};
}

Q power(const Q& x, unsigned order) {
    Q product = 1;
    for (unsigned i = 0; i < order; ++i)
        product *= x;
    return product;
}

Z factorial(unsigned n) {
    Z product = 1;
    for (unsigned i = 2; i <= n; ++i)
        product *= i;
    return product;
}

void unit_moments(std::span<const pg::PgLineQuadratureNode> rule, unsigned degree) {
    REQUIRE(rule.size() == degree + 1);
    Q previous = 0;
    for (const auto& node : rule) {
        const auto position = exact(node.coordinate);
        CHECK(position > previous);
        CHECK(position < 1);
        CHECK(exact(node.weight) > 0);
        previous = position;
    }
    for (unsigned k = 0; k <= degree; ++k) {
        Q observed = 0;
        for (const auto& node : rule)
            observed += exact(node.weight) * power(exact(node.coordinate), k);
        CAPTURE(k, degree);
        CHECK(observed == Q{1, k + 1});
    }
}

void triangle_moment(const pg::PgVolumeProductRule& volume, unsigned a, unsigned b) {
    Q radial = 0;
    Q transverse = 0;
    for (const auto& u : volume.radial) {
        const auto x = exact(u.coordinate);
        const Q side = 1 - x;
        radial += exact(u.weight) * power(x, a) * power(side, b + 1);
    }
    for (const auto& v : volume.transverse)
        transverse += exact(v.weight) * power(exact(v.coordinate), b);
    const Q continuous{factorial(a) * factorial(b), factorial(a + b + 2)};
    CAPTURE(a, b);
    CHECK(radial * transverse == continuous);
}

void check_rule(const CasePgFlatQuadratureView& rule, unsigned surface, unsigned depth) {
    CHECK(rule.surface_degree() == surface);
    CHECK(rule.thickness_degree() == depth);
    const auto volume = rule.volume();
    // The Duffy Jacobian raises the radial degree even when a is zero.
    triangle_moment(volume, 0, surface);
    triangle_moment(volume, surface, 0);
    triangle_moment(volume, surface / 2, surface - surface / 2);
    unit_moments(volume.radial, surface + 1);
    unit_moments(volume.transverse, surface);
    unit_moments(volume.depth, depth);
    const auto side = rule.lateral();
    CHECK(side.edge.data() == volume.transverse.data());
    CHECK(side.depth.data() == volume.depth.data());
}
} // namespace

TEST_CASE("Case quadrature owns exact positive primary and independent flat-shell rules",
          "[FD-10][N4-05][SI-D02][ST-08][verification][negative]") {
    auto input = case_with_rules();
    core::ResourcePlan memory{fixture::budget};
    const auto owning_plan =
        fixture::take(CasePgFlatQuadrature::prepare(si(input, memory), limits(), memory));
    const auto primary = fixture::take(owning_plan.primary());
    const auto independent = fixture::take(owning_plan.independent());
    check_rule(primary, 36, 8);
    check_rule(independent, 37, 9);
    const auto work = owning_plan.work();
    // Degree 37 supplies both primary radial and independent transverse factors.
    CHECK(work.partition_visits == 9 + 10 + 37 + 38 + 39);
    CHECK(work.scalar_operations > 0);
    CHECK(work.scalar_operations <= limits().maximum_scalar_operations);
    CHECK(work.allocated_owned_payload_bytes > 0);

    const auto source = si(input, memory);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = limits();
    cancelled.cancellation = stop.get_token();
    const auto rejected = CasePgFlatQuadrature::prepare(source, cancelled, memory);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().code == core::FailureCode::Cancelled);

    auto small_cap = limits();
    small_cap.maximum_scalar_operations = 10;
    const auto capped = CasePgFlatQuadrature::prepare(source, small_cap, memory);
    REQUIRE_FALSE(capped);
    CHECK(capped.error().code == core::FailureCode::ResourceExceeded);

    core::ResourcePlan empty{0};
    const auto unallocated = CasePgFlatQuadrature::prepare(source, limits(), empty);
    REQUIRE_FALSE(unallocated);
    CHECK(unallocated.error().code == core::FailureCode::ResourceExceeded);
    CHECK(empty.allocated_bytes() == 0);

    const auto field = [&](std::string_view name, std::string_view value) {
        auto changed = input;
        changed.field("numerics")
            .field("quadrature")
            .field("structure")
            .set(std::string{name}, fixture::json(value));
        const auto unchecked = CasePgFlatQuadrature::prepare(si(changed, memory), limits(), memory);
        REQUIRE_FALSE(unchecked);
        CHECK(unchecked.error().code == core::FailureCode::PrecisionUnresolved);
    };
    field("surface_degree", "35");
    field("thickness_points", "8");
    field("independent_surface_degree", "38");
    field("independent_thickness_points", "11");
    // Failed requests leave the original owner live, with the same independent rule.
    CHECK(fixture::take(owning_plan.independent()).surface_degree() == 37);
}
