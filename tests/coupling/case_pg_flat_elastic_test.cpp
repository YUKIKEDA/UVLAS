#include "../io/reference_declarations_fixture.hpp"
#include "../structure/pg_partition_test_support.hpp"
#include "coupling/case_pg_flat_elastic.hpp"
#include "coupling/case_pg_flat_line_search.hpp"
#include "structure/exact_polynomial_detail.hpp"
#include "structure/pg_flat_placement.hpp"

#include <boost/multiprecision/cpp_int.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <map>
#include <tuple>

namespace {
using namespace uvlas;
namespace fixture = test::declaration_fixture;
namespace pg = structure;
using coupling::detail::CasePgChart;
using coupling::detail::CasePgChartLimits;
using coupling::detail::CasePgFlatElastic;
using coupling::detail::CasePgFlatQuadrature;
using coupling::detail::CasePgReferenceLimits;
using coupling::detail::CasePgRuleBinding;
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

pg::ExactRational own(const Q& value, const pg::PgReferenceLimits& work,
                      core::ResourcePlan& memory) {
    return fixture::take(pg::ExactRational::from_integer_pair(
        numerator(value).str(), denominator(value).str(), work.algebra, memory));
}

CasePgChart prepare_placement_chart(const io::SiCase& input, const pg::PgReferenceLimits& work,
                                    core::Workspace& workspace, core::ResourcePlan& memory) {
    constexpr auto profile = std::uint64_t{48} << 30U;
    constexpr std::uint64_t steps = 10'000'000'000'000;
    const CasePgReferenceLimits geometry{{work.algebra, 4, {}},
                                         {work.algebra, 2000, 20'000'000, 100'000, {}},
                                         partition_test::limits(),
                                         work,
                                         100'000,
                                         {}};
    auto factor = work;
    factor.algebra.maximum_value_bits = 65'536;
    factor.algebra.maximum_work_bits = 262'144;
    const CasePgChartLimits limits{
        geometry,
        {profile, steps, 128, {}},
        {768, 704},
        {factor, steps},
        {768, 192},
        {profile, steps, {}},
        factor,
        {work.algebra, 10'000, coupling::detail::case_motion_frame_interval_scratch_bytes},
        {factor, 120'000},
        {factor, 1, 1, 500, 120'000},
        {factor, 512, 960, 140'000},
        100'000};
    const auto sixth = own(Q{1, 6}, work, memory), third = own(Q{1, 3}, work, memory);
    std::array<pg::ExactRational, 6> positions;
    for (std::size_t i = 0; i < positions.size(); ++i)
        positions[i] = own(Q{2 * i + 1, 12}, work, memory);
    const std::array<pg::PgLineQuadratureNode, 6> plane{{{positions[0], sixth},
                                                         {positions[1], sixth},
                                                         {positions[2], sixth},
                                                         {positions[3], sixth},
                                                         {positions[4], sixth},
                                                         {positions[5], sixth}}};
    const auto quarter = own(Q{1, 4}, work, memory), half = own(Q{1, 2}, work, memory),
               upper = own(Q{3, 4}, work, memory);
    const std::array depth{pg::PgLineQuadratureNode{quarter, third},
                           pg::PgLineQuadratureNode{half, third},
                           pg::PgLineQuadratureNode{upper, third}};
    const std::array rule{CasePgRuleBinding{1, pg::PgVolumeProductRule{plane, plane, depth}}};
    return fixture::take(
        coupling::detail::prepare_case_pg_chart(input, rule, limits, workspace, memory));
}

fixture::JsonToken coupon() {
    auto input = case_with_rules();
    auto& model = input.field("model");
    auto& geometry = model.field("geometry").elements.front();
    geometry.set("reference_length", fixture::json("2"));
    geometry.field("thickness").set("values", fixture::json("[0.00254,0.00254,0.00254,0.00254]"));
    auto& materials = model.field("materials").elements;
    materials[0].set("young", fixture::json("100"));
    materials[0].set("density", fixture::json("2"));
    materials[0].set("poisson", fixture::json("0.25"));
    auto second = materials[0];
    second.set("id", fixture::string("8"));
    second.set("young", fixture::json("160"));
    second.set("density", fixture::json("5"));
    second.set("poisson", fixture::json("-0.125"));
    materials.push_back(std::move(second));
    auto& layers = model.field("shells").elements.front().field("layers").elements;
    auto upper = layers.front();
    layers.front().set("interval", fixture::json(R"([
        {"numerator":"-1","denominator":"1"},{"numerator":"-1","denominator":"3"}
    ])"));
    upper.set("id", fixture::string("3"));
    upper.set("material", fixture::string("8"));
    upper.set("interval", fixture::json(R"([
        {"numerator":"-1","denominator":"3"},{"numerator":"1","denominator":"1"}
    ])"));
    layers.push_back(std::move(upper));
    return input;
}

constexpr int length = 2;

Q height() {
    return {127, 50'000};
}

/// Reconstruct L s ζ² from nodal c hats and the actual selected rank, then invert T.
std::vector<Q> thickness_mode(const pg::PgPreparedPatch& patch, const pg::PgReferenceLimits& work,
                              core::ResourcePlan& memory) {
    const auto& conditioned = patch.conditioning();
    const auto* basis = fixture::take(conditioned.reference_basis());
    const auto* rank = fixture::take(basis->rank());
    const auto sources = fixture::take(rank->provenance());
    const auto subdivisions = fixture::take(rank->witness()).n;
    std::vector<Q> target(patch.reference_coordinates().size());
    for (std::size_t i = 0; i < target.size(); ++i) {
        for (std::size_t j = 0; j < sources.size(); ++j) {
            if (sources[j].kind != pg::PgCoefficientKind::BasicC)
                continue;
            const auto raw =
                fixture::take(rank->original({static_cast<core::Index>(i)},
                                             {static_cast<core::Index>(j)}, work.algebra, memory));
            target[i] += Q{sources[j].first, subdivisions} * exact(raw);
        }
    }
    const Q depth_scale = height() / (2 * length);
    const Q factor = 2 * length / (depth_scale * depth_scale);
    for (auto& item : target)
        item *= factor;
    const auto entry = [&](std::size_t i, std::size_t j) {
        return exact(fixture::take(conditioned.transform_coefficient(
            {static_cast<core::Index>(i)}, {static_cast<core::Index>(j)}, work.algebra, memory)));
    };
    for (std::size_t n = target.size(); n > 0; --n) {
        const auto i = n - 1;
        for (std::size_t j = i + 1; j < target.size(); ++j)
            if (target[j] != 0)
                target[i] -= entry(i, j) * target[j];
        target[i] /= entry(i, i);
    }
    return target;
}

using Power = std::pair<unsigned, unsigned>;
using Poly = std::map<Power, Q>; // s and ζ powers in global chart coordinates.

Poly add(Poly a, const Poly& b) {
    for (const auto& [power, weight] : b)
        a[power] += weight;
    return a;
}
Poly scale(Poly a, const Q& factor) {
    for (auto& [power, value] : a)
        value *= factor;
    return a;
}
Poly multiply(const Poly& a, const Poly& b) {
    Poly c;
    for (const auto& [p, x] : a)
        for (const auto& [q, y] : b)
            c[{p.first + q.first, p.second + q.second}] += x * y;
    return c;
}

struct Layer {
    Q young, poisson, density, lower, upper;
};

Q integrate(const Poly& p, const Layer& layer) {
    Q result;
    for (const auto& [ij, coefficient] : p) {
        const auto [i, j] = ij;
        result += coefficient * (power(layer.upper, j + 1) - power(layer.lower, j + 1)) /
                  ((i + 1) * (j + 1));
    }
    return length * length * height() * result / 2;
}

struct Green {
    Poly xx, zz, xz;
};

// Separate closed form for x displacement Ls(b + a ζ²). Use a global
// rectangle integral instead of the product triangle/layer pushforward.
Green analytical_strain(const Q& a, const Q& b) {
    const Poly u{{{0, 0}, b}, {{0, 2}, a}};
    const Poly v{{{1, 1}, 4 * length * a / height()}};
    return {add(u, scale(multiply(u, u), Q{1, 2})), scale(multiply(v, v), Q{1, 2}),
            scale(multiply(add(u, Poly{{{0, 0}, Q{1}}}), v), Q{1, 2})};
}
Q energy(const Q& a, const Q& b, const Layer& layer) {
    const Q two_mu = layer.young / (1 + layer.poisson);
    const Q lambda = two_mu * layer.poisson / (1 - 2 * layer.poisson);
    const auto e = analytical_strain(a, b);
    const auto trace = add(e.xx, e.zz);
    const auto square =
        add(add(multiply(e.xx, e.xx), multiply(e.zz, e.zz)), scale(multiply(e.xz, e.xz), Q{2}));
    return integrate(add(scale(square, two_mu / 2), scale(multiply(trace, trace), lambda / 2)),
                     layer);
}

Q geometric(const Q& a, const Layer& layer) {
    const Q two_mu = layer.young / (1 + layer.poisson);
    const Q lambda = two_mu * layer.poisson / (1 - 2 * layer.poisson);
    const auto e = analytical_strain(a, Q{0});
    const auto sxx = add(scale(e.xx, two_mu), scale(add(e.xx, e.zz), lambda));
    const auto sxz = scale(e.xz, two_mu);
    return integrate(add(multiply(sxx, Poly{{{0, 2}, Q{1}}}),
                         multiply(sxz, Poly{{{1, 1}, 4 * length / height()}})),
                     layer);
}

Q pairing(std::span<const pg::PgCartesianExactPosition> covector,
          std::span<const pg::PgCartesianExactPosition> probe) {
    REQUIRE(covector.size() == probe.size());
    Q work;
    for (std::size_t i = 0; i < covector.size(); ++i)
        for (std::size_t axis = 0; axis < 3; ++axis)
            if (covector[i][axis].sign() != 0 && probe[i][axis].sign() != 0)
                work += exact(covector[i][axis]) * exact(probe[i][axis]);
    return work;
}

std::array<Q, 2> enclosed_pairing(std::span<const pg::PgShellCartesianEnclosure> covector,
                                  std::span<const pg::PgCartesianExactPosition> probe) {
    REQUIRE(covector.size() == probe.size());
    std::array<Q, 2> work;
    for (std::size_t i = 0; i < covector.size(); ++i)
        for (std::size_t a = 0; a < 3; ++a) {
            const auto weight = exact(probe[i][a]);
            const auto& lane = covector[i][a];
            work[0] += weight * exact(weight < 0 ? lane.upper : lane.lower);
            work[1] += weight * exact(weight < 0 ? lane.lower : lane.upper);
        }
    return work;
}

template <class Fn>
Q derivative(const Fn& polynomial, const Q& argument) {
    // Five values give the exact derivative of any quartic polynomial.
    const Q h{1, 2048};
    return (polynomial(argument - 2 * h) - 8 * polynomial(argument - h) +
            8 * polynomial(argument + h) - polynomial(argument + 2 * h)) /
           (12 * h);
}
} // namespace

TEST_CASE("Flat triangle and layer moments cover the complete degree envelope",
          "[FD-10][ST-08][verification]") {
    core::ResourcePlan memory{fixture::budget};
    const auto moments = fixture::take(pg::detail::PgFlatMoments::prepare(limits(), memory));
    std::array<Z, 39> factorial;
    factorial[0] = 1;
    for (std::size_t i = 1; i < factorial.size(); ++i)
        factorial[i] = factorial[i - 1] * i;
    std::size_t k = 0;
    REQUIRE(moments.plane().size() == 703);
    for (unsigned degree = 0; degree <= 36; ++degree)
        for (unsigned u = 0; u <= degree; ++u)
            CHECK(exact(moments.plane()[k++]) ==
                  Q{factorial[u] * factorial[degree - u], factorial[degree + 2]});
    REQUIRE(moments.depth().size() == 9);
    for (std::size_t i = 0; i < moments.depth().size(); ++i)
        CHECK(exact(moments.depth()[i]) == Q{1, i + 1});
}

TEST_CASE("Case flat moments retain the nonaffine terms of elasticity and consistent mass",
          "[FD-10][ST-08][SH-D02][SH-D07][N4-06][verification][negative]") {
    const Q amplitude{1, 32768};
    const std::array layers{Layer{Q{100}, Q{1, 4}, Q{2}, Q{-1}, Q{-1, 3}},
                            Layer{Q{160}, Q{-1, 8}, Q{5}, Q{-1, 3}, Q{1}}};
    core::ResourcePlan memory{fixture::budget};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    const auto document = coupon();
    const auto source = si(document, memory);
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    const auto bound = fixture::take(chart.static_point_patch(numerics::PatchId{1}, 1));
    const auto quadrature = fixture::take(CasePgFlatQuadrature::prepare(source, work, memory));
    const auto before_elastic = memory.allocated_bytes();
    const auto elastic =
        fixture::take(CasePgFlatElastic::prepare(source, bound, quadrature, work, memory));
    CHECK(elastic.work().allocated_owned_payload_bytes ==
          memory.allocated_bytes() - before_elastic);
    CHECK(elastic.work().scalar_operations > 0);
    auto incompatible = document;
    incompatible.field("model").field("materials").elements[0].set("young", fixture::json("101"));
    const auto foreign_source = si(incompatible, memory);
    const auto foreign_quadrature =
        fixture::take(CasePgFlatQuadrature::prepare(foreign_source, work, memory));
    const auto wrong_source =
        CasePgFlatElastic::prepare(source, bound, foreign_quadrature, work, memory);
    REQUIRE_FALSE(wrong_source);
    CHECK(wrong_source.error().code == core::FailureCode::StaleGeneration);
    const auto& patch = bound.patch();
    const auto identity = fixture::take(patch.info()).identity;
    const auto q0 = patch.reference_coordinates();
    const auto coefficients = thickness_mode(patch, work, memory);
    const auto& fixed = chart.chart();
    const auto id = fixture::take(fixed.identity());
    const auto free = fixed.free_columns();
    std::vector<pg::PgCartesianExactPosition> displacement(free.size()), affine(free.size()),
        state(free.size());
    for (std::size_t i = 0; i < free.size(); ++i) {
        const auto row = static_cast<std::size_t>(free[i]);
        displacement[i][0] = own(coefficients[row], work, memory);
        affine[i][0] = own(exact(q0[row][0]), work, memory);
        for (unsigned axis = 0; axis < 3; ++axis)
            state[i][axis] =
                own(exact(q0[row][axis]) + amplitude * exact(displacement[i][axis]), work, memory);
    }
    const auto q = fixture::take(fixed.lift({id, state}, work, workspace, memory));
    const auto h = fixture::take(fixed.tangent({id, displacement}, work, workspace, memory));
    const auto v = fixture::take(fixed.tangent({id, affine}, work, workspace, memory));
    const auto mass_before = memory.allocated_bytes();
    const auto mass =
        fixture::take(elastic.mass_action(bound, {identity, h.values()}, work, memory));
    REQUIRE(mass.patch == identity);
    CHECK(mass.work.allocated_owned_payload_bytes == memory.allocated_bytes() - mass_before);
    const auto rho_moment = [&layers](unsigned depth) {
        Q value;
        for (const auto& layer : layers)
            value += layer.density * integrate(Poly{{{0, depth}, Q{1}}}, layer);
        return value;
    };
    CHECK(exact(mass.mass_kg) == rho_moment(0));
    const Q mass_pairing = length * length * rho_moment(2) / 3;
    CHECK(pairing(mass.action_kg_metres.values(), v.values()) == mass_pairing);
    CHECK(pairing(mass.action_kg_metres.values(), h.values()) ==
          length * length * rho_moment(4) / 3);
    const auto reverse_mass =
        fixture::take(elastic.mass_action(bound, {identity, v.values()}, work, memory));
    CHECK(pairing(reverse_mass.action_kg_metres.values(), h.values()) == mass_pairing);
    const auto fixed_mass = fixture::take(
        fixed.transpose({id, mass.action_kg_metres.values()}, work, workspace, memory));
    CHECK(pairing(fixed_mass.independent_force.values(), affine) == mass_pairing);

    // The required z-normal scalar field on this flat graph is (h / 2L) ζ.
    // Put that field in the x lane to probe the nonzero, asymmetric cubic mass moment.
    const auto normal =
        fixture::take(patch.conditioning().required_coordinates({29}, work, workspace, memory));
    REQUIRE(normal.size() == q0.size());
    std::vector<pg::PgCartesianExactPosition> odd(normal.size());
    for (std::size_t i = 0; i < normal.size(); ++i)
        odd[i][0] = own(exact(normal.values()[i]) * 2 * length / height(), work, memory);
    const Q odd_mixed = length * rho_moment(3) / 2;
    REQUIRE(odd_mixed != 0);
    CHECK(pairing(mass.action_kg_metres.values(), odd) == odd_mixed);

    std::vector<pg::PgCartesianExactPosition> zero_direction(q0.size());
    const auto zero_mass =
        fixture::take(elastic.mass_action(bound, {identity, zero_direction}, work, memory));
    CHECK(exact(zero_mass.mass_kg) == rho_moment(0));
    for (const auto& row : zero_mass.action_kg_metres.values())
        for (const auto& component : row)
            CHECK(component.sign() == 0);

    auto exhausted = work;
    exhausted.maximum_scalar_operations = 1;
    const auto exhausted_mass =
        elastic.mass_action(bound, {identity, h.values()}, exhausted, memory);
    REQUIRE_FALSE(exhausted_mass);
    CHECK(exhausted_mass.error().code == core::FailureCode::ResourceExceeded);
    auto wrong_direction = identity;
    wrong_direction.bytes.front() ^= std::byte{1};
    const auto stale = elastic.mass_action(bound, {wrong_direction, h.values()}, work, memory);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    const auto before_placement = memory.allocated_bytes();
    const auto f_owner = fixture::take(pg::detail::PgFlatPlacement::prepare(
        patch, pg::PgShellPatchState{identity, q.values()}, work, memory));
    CHECK(f_owner.work().allocated_owned_payload_bytes ==
          memory.allocated_bytes() - before_placement);
    CHECK(f_owner.work().scalar_operations > 0);
    const auto h_owner = fixture::take(pg::detail::PgFlatPlacement::prepare_direction(
        patch, pg::PgShellPatchDirection{identity, h.values()}, work, memory));
    const auto v_owner = fixture::take(pg::detail::PgFlatPlacement::prepare_direction(
        patch, pg::PgShellPatchDirection{identity, v.values()}, work, memory));
    const auto basis = fixture::take(patch.conditioning().reference_basis());
    const auto partition = fixture::take(basis->source());
    const auto volumes = fixture::take(partition.partition.volumes());
    REQUIRE(volumes.size() == 16);
    // Use the same supported nonaffine field with a large, independently chosen odd
    // denominator. Its coefficients fit for the first two powers, while the quartic
    // no longer fits in the smaller value budget. Its physical magnitude stays O(1).
    const Z power_of_two = Z{1} << 300;
    const Q direction_scale = -4 * amplitude * Q{power_of_two + 1, power_of_two + 17};
    for (auto& row : displacement)
        row[0] = own(exact(row[0]) * direction_scale, work, memory);
    const auto scaled_h = fixture::take(fixed.tangent({id, displacement}, work, workspace, memory));
    const auto scaled_owner = fixture::take(pg::detail::PgFlatPlacement::prepare_direction(
        patch, {identity, scaled_h.values()}, work, memory));
    auto narrow = work;
    narrow.algebra.maximum_value_bits = 1024;
    std::array<Q, 5> lower{}, upper{};
    for (core::Index i = 0; std::cmp_less(i, volumes.size()); ++i) {
        const auto f = fixture::take(f_owner.gradient(patch, i, work, memory));
        const auto delta = fixture::take(scaled_owner.gradient(patch, i, work, memory));
        const auto wide =
            fixture::take(elastic.volume_energy_coefficients(bound, f, delta, work, memory));
        const auto fallback =
            fixture::take(elastic.volume_energy_coefficients(bound, f, delta, narrow, memory));
        CHECK_FALSE(wide.projection_fractional_bits);
        REQUIRE(fallback.projection_fractional_bits == 256);
        CHECK(wide.quartic.lower.denominator_bits() > narrow.algebra.maximum_value_bits);
        CHECK(fallback.work.scalar_operations > 0);
        if (i == 0) {
            auto low = work;
            REQUIRE(wide.work.scalar_operations > 0);
            low.maximum_scalar_operations = wide.work.scalar_operations - 1;
            const auto operations =
                elastic.volume_energy_coefficients(bound, f, delta, low, memory);
            REQUIRE_FALSE(operations);
            CHECK(operations.error().code == core::FailureCode::ResourceExceeded);
            CHECK_FALSE(operations.error().details.resources);

            low = work;
            REQUIRE(wide.work.partition_visits > 0);
            low.maximum_partition_visits = wide.work.partition_visits - 1;
            const auto visits = elastic.volume_energy_coefficients(bound, f, delta, low, memory);
            REQUIRE_FALSE(visits);
            CHECK(visits.error().code == core::FailureCode::ResourceExceeded);
            CHECK_FALSE(visits.error().details.resources);

            low = work;
            // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
            std::stop_source cancelled;
            cancelled.request_stop();
            low.cancellation = cancelled.get_token();
            const auto stopped = elastic.volume_energy_coefficients(bound, f, delta, low, memory);
            REQUIRE_FALSE(stopped);
            CHECK(stopped.error().code == core::FailureCode::Cancelled);
        }
        const std::array projected{&fallback.quadratic, &fallback.cubic, &fallback.quartic};
        const std::array expected{&wide.quadratic, &wide.cubic, &wide.quartic};
        for (std::size_t k = 0; k < projected.size(); ++k) {
            const auto lo = exact(projected[k]->lower);
            const auto hi = exact(projected[k]->upper);
            CHECK(lo <= exact(expected[k]->lower));
            CHECK(hi >= exact(expected[k]->upper));
            lower[k + 2] += lo;
            upper[k + 2] += hi;
        }
    }
    {
        // F=I and H=diag(r,0,0). Forming H^T H as an exact rational
        // would exceed 1024 bits even though H itself fits.
        const Z long_denominator = (Z{1} << 800) + 17;
        const Q r{long_denominator - 16, long_denominator};
        auto f = fixture::take(f_owner.gradient(patch, 0, work, memory));
        auto direction = fixture::take(scaled_owner.gradient(patch, 0, work, memory));
        for (auto& term : f.terms.values())
            term.tensor = {};
        for (auto& term : direction.terms.values())
            term.tensor = {};
        for (const auto entry : {0U, 4U, 8U})
            f.terms.values().front().tensor[entry] = own(Q{1}, work, memory);
        direction.terms.values().front().tensor[0] = own(r, work, memory);
        REQUIRE(direction.terms.values().front().tensor[0].denominator_bits() == 801);
        REQUIRE(denominator(Q{r * r}) > (Z{1} << narrow.algebra.maximum_value_bits));
        const auto bounded =
            fixture::take(elastic.volume_energy_coefficients(bound, f, direction, narrow, memory));
        REQUIRE(bounded.projection_fractional_bits == 128);
        REQUIRE((f.layer == core::LayerId{1} || f.layer == core::LayerId{3}));
        const auto& layer = layers[f.layer == core::LayerId{1} ? 0 : 1];
        const Q two_mu = layer.young / (1 + layer.poisson);
        const Q lambda = two_mu * layer.poisson / (1 - 2 * layer.poisson);
        // Integral over the canonical prism is J/2; E_xx = r*a + (r*a)^2/2.
        const Q factor = (two_mu + lambda) * exact(f.jacobian_cubic_metres) / 4;
        const std::array<Q, 3> expected{factor * r * r, factor * r * r * r,
                                        factor * r * r * r * r / 4};
        const std::array actual{&bounded.quadratic, &bounded.cubic, &bounded.quartic};
        for (std::size_t k = 0; k < actual.size(); ++k) {
            CHECK(exact(actual[k]->lower) <= expected[k]);
            CHECK(expected[k] <= exact(actual[k]->upper));
            CHECK(exact(actual[k]->upper) - exact(actual[k]->lower) < Q{1, Z{1} << 110});
        }
    }
    const auto polynomial = [&](const Q& step) -> Q {
        const Q a = amplitude + direction_scale * step;
        return energy(a, Q{}, layers[0]) + energy(a, Q{}, layers[1]);
    };
    const Q at0 = polynomial(Q{}), at1 = polynomial(Q{1}), before1 = polynomial(Q{-1});
    const Q at2 = polynomial(Q{2}), before2 = polynomial(Q{-2});
    std::array<Q, 5> oracle{at0, Q{}, Q{}, Q{}, Q{}};
    oracle[4] = (at2 + before2 - 4 * (at1 + before1) + 6 * at0) / 24;
    oracle[3] = (at2 - before2 - 2 * (at1 - before1)) / 12;
    oracle[2] = (at1 + before1 - 2 * at0) / 2 - oracle[4];
    oracle[1] = (at1 - before1) / 2 - oracle[3];
    for (std::size_t k = 2; k < oracle.size(); ++k) {
        CHECK(lower[k] <= oracle[k]);
        CHECK(upper[k] >= oracle[k]);
        CHECK(upper[k] - lower[k] < Q{1, Z{1} << 100});
    }
    std::vector<pg::PgCartesianExactPosition> candidate_position(q.size());
    const Q candidate_fraction{power_of_two + 3, 8 * (power_of_two + 29)};
    for (std::size_t i = 0; i < candidate_position.size(); ++i)
        for (std::size_t axis = 0; axis < 3; ++axis)
            candidate_position[i][axis] = own(
                exact(q.values()[i][axis]) + exact(scaled_h.values()[i][axis]) * candidate_fraction,
                work, memory);
    const auto candidate_owner = fixture::take(
        pg::detail::PgFlatPlacement::prepare(patch, {identity, candidate_position}, work, memory));
    const auto gradients = fixture::take(candidate_owner.gradient(patch, 0, work, memory));
    std::vector<pg::detail::PgFlatGradientDual> unit_dual(gradients.terms.size());
    unit_dual.front()[0] = own(Q{1}, work, memory);
    auto scatter_budget = work;
    scatter_budget.maximum_scalar_operations = 1;
    pg::PgReferenceCallInfo spent;
    const auto refused_scatter = pg::detail::scatter_pg_flat_gradient(
        patch, gradients, unit_dual, scatter_budget, memory, spent);
    REQUIRE_FALSE(refused_scatter);
    CHECK(refused_scatter.error().code == core::FailureCode::ResourceExceeded);
    CHECK(spent.scalar_operations == 1);
    CHECK(spent.partition_visits > 0);
    const auto exact_candidate =
        fixture::take(elastic.volume_actions(bound, gradients, nullptr, work, memory));
    auto candidate_limits = narrow;
    candidate_limits.algebra.maximum_value_bits = 2304;
    REQUIRE(exact_candidate.energy_joules.lower.denominator_bits() >
            candidate_limits.algebra.maximum_value_bits);
    const auto bounded_candidate =
        fixture::take(elastic.volume_actions(bound, gradients, nullptr, candidate_limits, memory));
    CHECK(exact(bounded_candidate.energy_joules.lower) <=
          exact(exact_candidate.energy_joules.lower));
    CHECK(exact(bounded_candidate.energy_joules.upper) >=
          exact(exact_candidate.energy_joules.upper));
    CHECK(exact(bounded_candidate.energy_joules.upper) -
              exact(bounded_candidate.energy_joules.lower) <
          Q{1, Z{1} << 200});
    CHECK_FALSE(bounded_candidate.force_projection_fractional_bits);
    REQUIRE(bounded_candidate.original_force.size() == exact_candidate.original_force.size());
    auto force_limits = candidate_limits;
    force_limits.algebra.maximum_value_bits = 1536;
    const auto force_enclosure =
        fixture::take(elastic.volume_actions(bound, gradients, nullptr, force_limits, memory));
    REQUIRE(force_enclosure.force_projection_fractional_bits == 256);
    REQUIRE(force_enclosure.original_force.size() == exact_candidate.original_force.size());
    bool exceeds_force_cap = false;
    bool nonzero_force_width = false;
    for (std::size_t row = 0; row < exact_candidate.original_force.size(); ++row) {
        for (unsigned axis = 0; axis < 3; ++axis) {
            CAPTURE(row, axis);
            const auto& expected = exact_candidate.original_force.values()[row][axis];
            const auto& energy_only = bounded_candidate.original_force.values()[row][axis];
            const auto& enclosed = force_enclosure.original_force.values()[row][axis];
            CHECK(energy_only.lower == expected.lower);
            CHECK(energy_only.upper == expected.upper);
            CHECK(exact(enclosed.lower) <= exact(expected.lower));
            CHECK(exact(enclosed.upper) >= exact(expected.upper));
            const Q width = exact(enclosed.upper) - exact(enclosed.lower);
            CHECK(width < Q{1, Z{1} << 95});
            exceeds_force_cap |=
                expected.lower.denominator_bits() > force_limits.algebra.maximum_value_bits;
            nonzero_force_width |= width > 0;
        }
    }
    CHECK(exceeds_force_cap);
    CHECK(nonzero_force_width);
    // A second odd denominator forces projection at both grid widths. Keep the
    // exact force from the full-width evaluation as an independent grid check.
    {
        std::vector<pg::PgCartesianExactPosition> expanded_position(q.size());
        const Z large = Z{1} << 1300;
        const Q fraction{large + 5, 8 * (large + 25)};
        for (std::size_t i = 0; i < expanded_position.size(); ++i)
            for (std::size_t axis = 0; axis < 3; ++axis)
                expanded_position[i][axis] =
                    own(exact(q.values()[i][axis]) + exact(scaled_h.values()[i][axis]) * fraction,
                        work, memory);
        const auto placement = fixture::take(pg::detail::PgFlatPlacement::prepare(
            patch, {identity, expanded_position}, work, memory));
        const auto gradient = fixture::take(placement.gradient(patch, 0, work, memory));
        const auto reference =
            fixture::take(elastic.volume_actions(bound, gradient, nullptr, work, memory));
        REQUIRE_FALSE(reference.force_projection_fractional_bits);
        auto caps = work;
        caps.algebra.maximum_value_bits = 4096;
        const auto ordinary =
            fixture::take(elastic.volume_actions(bound, gradient, nullptr, caps, memory));
        REQUIRE(ordinary.force_projection_fractional_bits == 384);
        const auto tighter = fixture::take(elastic.volume_actions(
            bound, gradient, nullptr, caps, memory, pg::detail::PgFlatForceGrid::Refined));
        REQUIRE(tighter.force_projection_fractional_bits == 512);
        REQUIRE(tighter.original_force.size() == reference.original_force.size());
        REQUIRE(ordinary.original_force.size() == reference.original_force.size());
        bool improved = false;
        for (std::size_t row = 0; row < reference.original_force.size(); ++row)
            for (unsigned axis = 0; axis < 3; ++axis) {
                const auto& before = ordinary.original_force.values()[row][axis];
                const auto& after = tighter.original_force.values()[row][axis];
                const auto& value = reference.original_force.values()[row][axis];
                CHECK(value.lower == value.upper);
                CHECK(exact(after.lower) <= exact(value.lower));
                CHECK(exact(after.upper) >= exact(value.upper));
                const Q prior_width = exact(before.upper) - exact(before.lower);
                const Q width = exact(after.upper) - exact(after.lower);
                CHECK(width <= prior_width);
                improved |= width < prior_width;
            }
        CHECK(improved);
    }
    const auto candidate_probe = fixture::take(h_owner.gradient(patch, 0, work, memory));
    const auto independent_work =
        fixture::take(elastic.volume_work(gradients, candidate_probe, nullptr, work, memory));
    CHECK(independent_work.original_force_work_joules.sign() > 0);
    const auto enclosed_work =
        enclosed_pairing(force_enclosure.original_force.values(), h.values());
    CHECK(enclosed_work[0] <= exact(independent_work.original_force_work_joules));
    CHECK(enclosed_work[1] >= exact(independent_work.original_force_work_joules));
    std::array<pg::PgMaterialEnclosure, 5> potential;
    for (std::size_t k = 0; k < potential.size(); ++k) {
        if (k < 2)
            lower[k] = upper[k] = oracle[k];
        potential[k] = {own(lower[k], work, memory), own(upper[k], work, memory)};
    }
    auto search = fixture::take(coupling::detail::prepare_case_pg_flat_line_search(
        source, potential, potential[1], narrow, memory));
    for (unsigned index = 0; index < 3; ++index) {
        const auto candidate = fixture::take(search.next(narrow, memory));
        const Q step = exact(candidate.step);
        const Q expected_potential = polynomial(step);
        CHECK(exact(candidate.potential.lower) <= expected_potential);
        CHECK(exact(candidate.potential.upper) >= expected_potential);
        CHECK(candidate.sufficient_decrease ==
              (expected_potential <= oracle[0] + step * oracle[1] / 10'000));
        if (index == 0)
            CHECK_FALSE(candidate.sufficient_decrease);
        if (index == 2)
            CHECK(candidate.sufficient_decrease);
    }

    std::array<Q, 2> measured_energy{}, measured_force{}, measured_material{}, measured_geom{};
    std::array<std::array<Q, 3>, 2> energy_coefficients{};
    Q measure;
    for (core::Index i = 0; std::cmp_less(i, volumes.size()); ++i) {
        const auto f = fixture::take(f_owner.gradient(patch, i, work, memory));
        const auto hv = fixture::take(h_owner.gradient(patch, i, work, memory));
        const auto vv = fixture::take(v_owner.gradient(patch, i, work, memory));
        const auto observed = fixture::take(elastic.volume_work(f, vv, &hv, work, memory));
        REQUIRE(observed.tangent);
        const auto batch = fixture::take(elastic.volume_actions(bound, f, &hv, work, memory));
        REQUIRE(batch.original_tangent_action);
        CHECK(batch.patch == identity);
        CHECK(batch.volume == i);
        CHECK(batch.layer == f.layer);
        CHECK(batch.original_force.size() == q0.size());
        CHECK(batch.original_tangent_action->size() == q0.size());
        CHECK(batch.energy_joules.lower == observed.energy_joules);
        CHECK(batch.energy_joules.upper == observed.energy_joules);
        CHECK_FALSE(batch.force_projection_fractional_bits);
        const auto force_work = enclosed_pairing(batch.original_force.values(), v.values());
        CHECK(force_work[0] == exact(observed.original_force_work_joules));
        CHECK(force_work[1] == exact(observed.original_force_work_joules));
        CHECK(pairing(batch.original_tangent_action->values(), v.values()) ==
              exact(observed.tangent->material_joules) + exact(observed.tangent->geometric_joules));
        const auto triangle = fixture::take(elastic.volume_tangent_moments(bound, f, work, memory));
        CHECK(triangle.retained_rational_slots() > 2);
        CHECK(triangle.retained_rational_slots() <= 2 + 45 * 950);
        const auto mixed_tangent = fixture::take(triangle.contract(vv, hv, work, memory));
        CHECK(exact(mixed_tangent.joules) ==
              exact(observed.tangent->material_joules) + exact(observed.tangent->geometric_joules));
        CHECK(fixture::take(triangle.contract(hv, vv, work, memory)).joules ==
              mixed_tangent.joules);
        CHECK(fixture::take(triangle.moment({2, 7, 4, 1, 2})).get() ==
              fixture::take(triangle.moment({7, 2, 4, 1, 2})).get());
        const auto layer = static_cast<std::size_t>(volumes[static_cast<std::size_t>(i)].layer);
        REQUIRE(layer < layers.size());
        measured_energy[layer] += exact(observed.energy_joules);
        const auto quartic =
            fixture::take(elastic.volume_energy_coefficients(bound, f, hv, work, memory));
        CHECK_FALSE(quartic.projection_fractional_bits.has_value());
        CHECK(quartic.quadratic.lower == quartic.quadratic.upper);
        CHECK(quartic.cubic.lower == quartic.cubic.upper);
        CHECK(quartic.quartic.lower == quartic.quartic.upper);
        energy_coefficients[layer][0] += exact(quartic.quadratic.lower);
        energy_coefficients[layer][1] += exact(quartic.cubic.lower);
        energy_coefficients[layer][2] += exact(quartic.quartic.lower);
        measured_force[layer] += exact(observed.original_force_work_joules);
        measured_material[layer] += exact(observed.tangent->material_joules);
        measured_geom[layer] += exact(observed.tangent->geometric_joules);
        measure += exact(f.jacobian_cubic_metres) / 2;
        if (i == 0) {
            const auto other_chart =
                prepare_placement_chart(foreign_source, work, workspace, memory);
            const auto other_bound =
                fixture::take(other_chart.static_point_patch(numerics::PatchId{1}, 1));
            CHECK(fixture::take(other_bound.patch().info()).identity == identity);
            const auto wrong_case_volume =
                elastic.volume_actions(other_bound, f, &hv, work, memory);
            REQUIRE_FALSE(wrong_case_volume);
            CHECK(wrong_case_volume.error().code == core::FailureCode::StaleGeneration);
            const auto wrong_case_mass =
                elastic.mass_action(other_bound, {identity, h.values()}, work, memory);
            REQUIRE_FALSE(wrong_case_mass);
            CHECK(wrong_case_mass.error().code == core::FailureCode::StaleGeneration);

            auto wrong_measure = fixture::take(f_owner.gradient(patch, i, work, memory));
            wrong_measure.jacobian_cubic_metres = own(Q{1}, work, memory);
            const auto unowned_measure =
                elastic.volume_actions(bound, wrong_measure, nullptr, work, memory);
            REQUIRE_FALSE(unowned_measure);
            CHECK(unowned_measure.error().code == core::FailureCode::StaleGeneration);
            const auto wrong_moments =
                elastic.volume_tangent_moments(bound, wrong_measure, work, memory);
            REQUIRE_FALSE(wrong_moments);
            CHECK(wrong_moments.error().code == core::FailureCode::StaleGeneration);
            const auto beyond = triangle.moment({0, 2, 18, 1, 0});
            REQUIRE_FALSE(beyond);
            CHECK(beyond.error().code == core::FailureCode::InvalidInput);

            // Prepare canonical basis rows once, then contract every selected upper
            // entry using the same constitutive moments over the original physical volume.
            const std::array<core::Index, 3> scalar_columns{
                0, static_cast<core::Index>(q0.size() / 2),
                static_cast<core::Index>(q0.size() - 1)};
            const auto native_basis = fixture::take(pg::detail::PgFlatOriginalBasisVolume::prepare(
                patch, f, scalar_columns, work, memory));
            std::uint64_t owned_slots = 1;
            for (std::size_t j = 0; j < scalar_columns.size(); ++j) {
                const auto row = fixture::take(native_basis.gradient(j));
                owned_slots += 3 * row.size();
                CHECK(std::ranges::is_sorted(row, {}, [](const auto& term) {
                    return std::tuple{term.depth, term.u + term.v, term.u};
                }));
                CHECK(std::ranges::all_of(row, [](const auto& term) {
                    return std::ranges::any_of(term.physical,
                                               [](const auto& value) { return value.sign() != 0; });
                }));
            }
            CHECK(native_basis.retained_rational_slots() == owned_slots);
            core::ResourcePlan no_basis_space{0};
            const auto refused_basis = pg::detail::PgFlatOriginalBasisVolume::prepare(
                patch, f, scalar_columns, work, no_basis_space);
            REQUIRE_FALSE(refused_basis);
            CHECK(refused_basis.error().code == core::FailureCode::ResourceExceeded);
            auto cancelled_basis_work = work;
            cancelled_basis_work.cancellation = partition_test::requested_stop_token();
            const auto cancelled_basis = pg::detail::PgFlatOriginalBasisVolume::prepare(
                patch, f, scalar_columns, cancelled_basis_work, no_basis_space);
            REQUIRE_FALSE(cancelled_basis);
            CHECK(cancelled_basis.error().code == core::FailureCode::Cancelled);
            CHECK(no_basis_space.allocated_bytes() == 0);
            const auto sparse =
                fixture::take(triangle.assemble_native(native_basis, 45, work, memory));
            CHECK(sparse.native_order == static_cast<core::Index>(3 * q0.size()));
            CHECK(sparse.scalar_columns == scalar_columns.size());
            REQUIRE(std::ranges::any_of(sparse.entries(), [](const auto& x) {
                return x.row < x.column && x.newtons_per_metre.sign() != 0;
            }));
            const auto less = [](const auto& x, const auto& y) {
                return std::pair{x.column, x.row} < std::pair{y.column, y.row};
            };
            CHECK(std::ranges::is_sorted(sparse.entries(), less));
            for (std::size_t entry = 0; entry < sparse.entries().size(); ++entry) {
                const auto& item = sparse.entries()[entry];
                CHECK(item.row <= item.column);
                CHECK(item.newtons_per_metre.sign() != 0);
                const auto canonical = exact(item.newtons_per_metre);
                const auto& stored =
                    pg::detail::ExactFactory::value(item.newtons_per_metre).backend();
                CHECK(Z{stored.num()} == numerator(canonical));
                CHECK(Z{stored.denom()} == denominator(canonical));
                if (entry != 0)
                    CHECK(less(sparse.entries()[entry - 1], item));
            }
            const std::array duplicate{scalar_columns[0], scalar_columns[0]};
            const auto duplicate_basis =
                pg::detail::PgFlatOriginalBasisVolume::prepare(patch, f, duplicate, work, memory);
            REQUIRE_FALSE(duplicate_basis);
            CHECK(duplicate_basis.error().code == core::FailureCode::InvalidInput);
            const auto other_volume = fixture::take(f_owner.gradient(patch, 1, work, memory));
            const auto other_basis = fixture::take(pg::detail::PgFlatOriginalBasisVolume::prepare(
                patch, other_volume, scalar_columns, work, memory));
            const auto wrong_volume_matrix =
                triangle.assemble_native(other_basis, 45, work, memory);
            REQUIRE_FALSE(wrong_volume_matrix);
            CHECK(wrong_volume_matrix.error().code == core::FailureCode::StaleGeneration);
            const auto cap = triangle.assemble_native(native_basis, 44, work, memory);
            REQUIRE_FALSE(cap);
            CHECK(cap.error().code == core::FailureCode::ResourceExceeded);
            core::ResourcePlan empty_native{0};
            const auto no_space = triangle.assemble_native(native_basis, 45, work, empty_native);
            REQUIRE_FALSE(no_space);
            CHECK(no_space.error().code == core::FailureCode::ResourceExceeded);
            auto stopped = work;
            stopped.cancellation = partition_test::requested_stop_token();
            const auto cancelled =
                triangle.assemble_native(native_basis, 45, stopped, empty_native);
            REQUIRE_FALSE(cancelled);
            CHECK(cancelled.error().code == core::FailureCode::Cancelled);
            CHECK(empty_native.allocated_bytes() == 0);
            const auto bounded = fixture::take(triangle.assemble_native(
                native_basis, 45, work, memory, pg::detail::PgFlatTangentAssembly::BoundedDyadic));
            CHECK(sparse.entry_radius.sign() == 0);
            const auto radius = exact(bounded.entry_radius);
            const Z grid = Z{1} << 128;
            CHECK(radius == Q{1, grid});
            const auto refined = fixture::take(triangle.assemble_native(
                native_basis, 45, work, memory, pg::detail::PgFlatTangentAssembly::RefinedDyadic));
            const auto refined_radius = exact(refined.entry_radius);
            CHECK(refined_radius == Q{1, Z{1} << 384});
            auto narrow_grid = work;
            narrow_grid.algebra.maximum_value_bits = 384;
            const auto too_narrow =
                triangle.assemble_native(native_basis, 45, narrow_grid, memory,
                                         pg::detail::PgFlatTangentAssembly::RefinedDyadic);
            REQUIRE_FALSE(too_narrow);
            CHECK(too_narrow.error().code == core::FailureCode::ResourceExceeded);
            const auto projected_moments = fixture::take(elastic.volume_tangent_moments(
                bound, f, work, memory, pg::detail::PgFlatTangentAssembly::BoundedDyadic));
            const auto projected = fixture::take(projected_moments.assemble_native(
                native_basis, 45, work, memory, pg::detail::PgFlatTangentAssembly::BoundedDyadic));
            const auto projection_radius = exact(projected.entry_radius);
            CHECK(projection_radius > radius);
            const auto finer_moments = fixture::take(elastic.volume_tangent_moments(
                bound, f, work, memory, pg::detail::PgFlatTangentAssembly::RefinedDyadic));
            const auto finer = fixture::take(finer_moments.assemble_native(
                native_basis, 45, work, memory, pg::detail::PgFlatTangentAssembly::RefinedDyadic));
            const auto finer_radius = exact(finer.entry_radius);
            CHECK(finer_radius < projection_radius);
            const auto inaccessible = projected_moments.moment({0, 0, 0, 0, 0});
            REQUIRE_FALSE(inaccessible);
            CHECK(inaccessible.error().code == core::FailureCode::PrecisionUnresolved);
            const auto unbounded_work = projected_moments.contract(vv, hv, work, memory);
            REQUIRE_FALSE(unbounded_work);
            CHECK(unbounded_work.error().code == core::FailureCode::PrecisionUnresolved);
            const auto matrix_at = [](const auto& assembled, core::Index lhs,
                                      core::Index rhs) -> Q {
                const auto [row, column] = std::minmax(lhs, rhs);
                const auto entries = assembled.entries();
                const auto found = std::ranges::find_if(
                    entries, [&](const auto& x) { return x.row == row && x.column == column; });
                return found == entries.end() ? Q{} : exact(found->newtons_per_metre);
            };

            // Probe individual original Cartesian rows, including the upper tail of T.
            std::vector<pg::PgCartesianExactPosition> unit(q0.size());
            for (const auto row : std::array<std::size_t, 3>{0, q0.size() / 2, q0.size() - 1}) {
                for (unsigned axis = 0; axis < 3; ++axis) {
                    CAPTURE(row, axis);
                    unit[row][axis] = own(Q{1}, work, memory);
                    const auto probe = fixture::take(pg::detail::PgFlatPlacement::prepare_direction(
                        patch, pg::PgShellPatchDirection{identity, unit}, work, memory));
                    const auto qualified = fixture::take(probe.gradient(patch, i, work, memory));
                    const auto single =
                        fixture::take(elastic.volume_work(f, qualified, &hv, work, memory));
                    REQUIRE(single.tangent);
                    CHECK(batch.original_force.values()[row][axis].lower ==
                          single.original_force_work_joules);
                    CHECK(batch.original_force.values()[row][axis].upper ==
                          single.original_force_work_joules);
                    CHECK(exact(batch.original_tangent_action->values()[row][axis]) ==
                          exact(single.tangent->material_joules) +
                              exact(single.tangent->geometric_joules));
                    const auto through_table =
                        fixture::take(triangle.contract(qualified, hv, work, memory));
                    CHECK(through_table.joules ==
                          batch.original_tangent_action->values()[row][axis]);
                    const auto native_column = static_cast<core::Index>(3 * row + axis);
                    const auto sampled =
                        fixture::take(elastic.volume_actions(bound, f, &qualified, work, memory));
                    REQUIRE(sampled.original_tangent_action);
                    for (const auto target : scalar_columns)
                        for (unsigned b = 0; b < 3; ++b) {
                            const auto expected =
                                exact(sampled.original_tangent_action
                                          ->values()[static_cast<std::size_t>(target)][b]);
                            CHECK(matrix_at(sparse, 3 * target + b, native_column) == expected);
                            const auto bounded_center =
                                matrix_at(bounded, 3 * target + b, native_column);
                            CHECK(bounded_center <= expected);
                            CHECK(expected <= bounded_center + radius);
                            const Q units = expected * grid;
                            Z lower_units = numerator(units) / denominator(units);
                            if (units < lower_units)
                                --lower_units;
                            CHECK(bounded_center == Q{lower_units, grid});
                            const auto refined_center =
                                matrix_at(refined, 3 * target + b, native_column);
                            CHECK(bounded_center <= refined_center);
                            CHECK(refined_center <= expected);
                            CHECK(expected < refined_center + refined_radius);
                            CHECK(refined_center + refined_radius <= bounded_center + radius);
                            const auto projected_center =
                                matrix_at(projected, 3 * target + b, native_column);
                            CHECK(abs(projected_center - expected) <= projection_radius);
                            const auto finer_center =
                                matrix_at(finer, 3 * target + b, native_column);
                            CHECK(abs(finer_center - expected) <= finer_radius);
                        }
                    unit[row][axis] = {};
                }
            }
            const auto reference = fixture::take(pg::detail::PgFlatPlacement::prepare(
                patch, pg::PgShellPatchState{identity, q0}, work, memory));
            const auto zero_strain = fixture::take(reference.gradient(patch, i, work, memory));
            core::ResourcePlan zero_force_budget{std::uint64_t{128} * 1024};
            const auto zero_force = fixture::take(
                elastic.volume_actions(bound, zero_strain, nullptr, work, zero_force_budget));
            CHECK(zero_force.work.allocated_owned_payload_bytes ==
                  zero_force_budget.allocated_bytes());
            auto wrong_reference = fixture::take(reference.gradient(patch, i, work, memory));
            wrong_reference.jacobian_cubic_metres = own(Q{1}, work, memory);
            const auto wrong_reference_force =
                elastic.volume_actions(bound, wrong_reference, nullptr, work, zero_force_budget);
            REQUIRE_FALSE(wrong_reference_force);
            CHECK(wrong_reference_force.error().code == core::FailureCode::StaleGeneration);
            const auto zero_strain_tangent =
                fixture::take(elastic.volume_actions(bound, zero_strain, &hv, work, memory));
            REQUIRE(zero_strain_tangent.original_tangent_action);
            CHECK(std::ranges::any_of(
                zero_strain_tangent.original_tangent_action->values(), [](const auto& row) {
                    return std::ranges::any_of(row,
                                               [](const auto& value) { return value.sign() != 0; });
                }));
            CHECK(zero_force.energy_joules.lower.sign() == 0);
            CHECK(zero_force.energy_joules.upper.sign() == 0);
            CHECK_FALSE(zero_force.original_tangent_action);
            core::ResourcePlan reference_moment_budget{std::uint64_t{1} << 20};
            const auto first_material = fixture::take(
                elastic.volume_tangent_moments(bound, zero_strain, work, reference_moment_budget));
            core::ResourcePlan reference_grid_budget{std::uint64_t{1} << 20};
            const auto reference_grid = fixture::take(
                elastic.volume_tangent_moments(bound, zero_strain, work, reference_grid_budget,
                                               pg::detail::PgFlatTangentAssembly::BoundedDyadic));
            std::array<Z, 21> factorial;
            factorial[0] = 1;
            for (std::size_t k = 1; k < factorial.size(); ++k)
                factorial[k] = factorial[k - 1] * k;
            const auto volume_measure = exact(zero_strain.jacobian_cubic_metres);
            for (unsigned degree = 0; degree <= 18; ++degree) {
                for (unsigned u = 0; u <= degree; ++u) {
                    const auto transverse_power = degree - u;
                    const Q plane{factorial[u] * factorial[transverse_power],
                                  factorial[degree + 2]};
                    for (unsigned depth = 0; depth <= 4; ++depth) {
                        const Q physical = volume_measure * plane / (depth + 1);
                        // Lower layer: λ=μ=40 Pa in the unrotated Cartesian frame.
                        for (unsigned a = 0; a < 9; ++a) {
                            for (unsigned b = a; b < 9; ++b) {
                                const auto first_axis = a / 3, first_derivative = a % 3;
                                const auto second_axis = b / 3, second_derivative = b % 3;
                                const auto multiplicity = (first_axis == first_derivative &&
                                                           second_axis == second_derivative) +
                                                          (first_axis == second_derivative &&
                                                           first_derivative == second_axis) +
                                                          (first_axis == second_axis &&
                                                           first_derivative == second_derivative);
                                const auto& value =
                                    fixture::take(
                                        first_material.moment({a, b, u, transverse_power, depth}))
                                        .get();
                                CHECK(exact(value) == 40 * multiplicity * physical);
                                const auto& grid_value =
                                    fixture::take(
                                        reference_grid.moment({b, a, u, transverse_power, depth}))
                                        .get();
                                CHECK(value == grid_value);
                            }
                        }
                    }
                }
            }
            CHECK(first_material.retained_rational_slots() == 3 * 950 + 2);
            CHECK(reference_grid.retained_rational_slots() ==
                  first_material.retained_rational_slots());
            const auto reference_action =
                fixture::take(elastic.volume_work(zero_strain, vv, &hv, work, memory));
            REQUIRE(reference_action.tangent);
            CHECK(reference_action.tangent->geometric_joules.sign() == 0);
            const auto contracted = fixture::take(first_material.contract(vv, hv, work, memory));
            CHECK(contracted.joules == reference_action.tangent->material_joules);

            const auto second_side =
                std::ranges::find_if(volumes, [](const auto& volume) { return volume.layer == 1; });
            REQUIRE(second_side != volumes.end());
            const auto upper_reference = fixture::take(reference.gradient(
                patch, static_cast<core::Index>(second_side - volumes.begin()), work, memory));
            const auto upper_moments =
                fixture::take(elastic.volume_tangent_moments(bound, upper_reference, work, memory));
            const auto& upper_layer = layers[1];
            const Q twice_mu = upper_layer.young / (1 + upper_layer.poisson);
            const Q lambda = twice_mu * upper_layer.poisson / (1 - 2 * upper_layer.poisson);
            REQUIRE(lambda < 0);
            const Q upper_measure = exact(upper_reference.jacobian_cubic_metres) / 2;
            const auto lambda_moment = fixture::take(upper_moments.moment({0, 4, 0, 0, 0}));
            const auto mu_moment = fixture::take(upper_moments.moment({1, 3, 0, 0, 0}));
            const auto normal_moment = fixture::take(upper_moments.moment({0, 0, 0, 0, 0}));
            CHECK(exact(lambda_moment.get()) == lambda * upper_measure);
            CHECK(exact(mu_moment.get()) == twice_mu * upper_measure / 2);
            CHECK(exact(normal_moment.get()) == (lambda + twice_mu) * upper_measure);
            for (const auto& row : zero_force.original_force.values())
                for (const auto& coefficient : row) {
                    CHECK(coefficient.lower.sign() == 0);
                    CHECK(coefficient.upper.sign() == 0);
                }
            const auto reverse = fixture::take(elastic.volume_work(f, hv, &vv, work, memory));
            REQUIRE(reverse.tangent);
            CHECK(exact(observed.tangent->material_joules) ==
                  exact(reverse.tangent->material_joules));
            CHECK(exact(observed.tangent->geometric_joules) ==
                  exact(reverse.tangent->geometric_joules));
            const auto wrong_kind = elastic.volume_work(f, f, &hv, work, memory);
            REQUIRE_FALSE(wrong_kind);
            CHECK(wrong_kind.error().code == core::FailureCode::InvalidInput);
            const auto foreign = fixture::take(v_owner.gradient(patch, 2, work, memory));
            const auto wrong_volume = elastic.volume_work(f, foreign, &hv, work, memory);
            REQUIRE_FALSE(wrong_volume);
            CHECK(wrong_volume.error().code == core::FailureCode::StaleGeneration);
            auto capped = work;
            capped.maximum_scalar_operations = 0;
            const auto no_budget = elastic.volume_work(f, vv, &hv, capped, memory);
            REQUIRE_FALSE(no_budget);
            CHECK(no_budget.error().code == core::FailureCode::ResourceExceeded);
        }
    }
    CHECK(measure == length * length * height());
    for (std::size_t i = 0; i < layers.size(); ++i) {
        const auto& layer = layers[i];
        const auto ub = [&](const Q& b) { return energy(amplitude, b, layer); };
        const auto mixed = [&](const Q& a) {
            return derivative([&](const Q& b) { return energy(a, b, layer); }, Q{0});
        };
        CAPTURE(i);
        CHECK(measured_energy[i] == energy(amplitude, Q{0}, layer));
        // Remove the constant and odd/even lower powers from independent
        // analytic energy evaluations at ±a and ±2a. This tests the three
        // high coefficients with no production strain or quadrature calls.
        const auto energy_at = [&](const Q& alpha) {
            return energy(amplitude + alpha, Q{0}, layer);
        };
        const Q a{1, 16384};
        const Q u0 = energy_at(Q{0});
        const Q even1 = (energy_at(a) + energy_at(-a)) / 2 - u0;
        const Q even2 = (energy_at(2 * a) + energy_at(-2 * a)) / 2 - u0;
        const Q odd1 = (energy_at(a) - energy_at(-a)) / 2;
        const Q odd2 = (energy_at(2 * a) - energy_at(-2 * a)) / 2;
        const Q c4 = (even2 - 4 * even1) / (12 * a * a * a * a);
        const Q c3 = (odd2 - 2 * odd1) / (6 * a * a * a);
        const Q c2 = even1 / (a * a) - c4 * a * a;
        CHECK(energy_coefficients[i] == (std::array<Q, 3>{c2, c3, c4}));

        CHECK(measured_force[i] == derivative(ub, Q{0}));
        CHECK(measured_geom[i] == geometric(amplitude, layer));
        REQUIRE(measured_geom[i] != 0);
        CHECK(measured_material[i] + measured_geom[i] == derivative(mixed, amplitude));
    }
}
