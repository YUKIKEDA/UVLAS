#include "../io/reference_declarations_fixture.hpp"
#include "../numerics/sparse_test_support.hpp"
#include "../structure/pg_partition_test_support.hpp"
#include "coupling/case_pg_flat_convergence.hpp"
#include "coupling/case_pg_flat_displacement.hpp"
#include "coupling/case_pg_flat_equilibrium.hpp"
#include "coupling/case_pg_flat_line_search.hpp"
#include "coupling/case_pg_flat_momentum.hpp"
#include "coupling/case_pg_flat_newton_policy.hpp"
#include "coupling/case_pg_flat_observation_budget.hpp"
#include "coupling/case_pg_flat_observation_csv.hpp"
#include "coupling/case_pg_flat_quadrature.hpp"
#include "coupling/case_pg_flat_reaction.hpp"
#include "coupling/case_pg_flat_reaction_observation.hpp"
#include "coupling/case_pg_flat_trial.hpp"
#include "structure/exact_polynomial_detail.hpp"
#include "structure/pg_flat_orientation.hpp"
#include "structure/pg_flat_reduction.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#ifdef UVLAS_FLAT_RHS_CHECKPOINT
#include "../io/reference_file_test_fixture.hpp"
#include "app/flat_replay_profile.hpp"
#include "app/recover_flat_rhs.hpp"
#include "app/recover_static_case.hpp"
#include "app/si_catalog_preview.hpp"
#include "app/standalone_resume.hpp"
#include "coupling/case_pg_flat_replay.hpp"
#include "coupling/checkpoint_execution_environment.hpp"
#include "coupling/checkpoint_flat_projected_rhs.hpp"
#include "flat_checkpoint_groups_test.hpp"
#include "source_digest.hpp"
#include "structure/pg_flat_correction.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <nlohmann/json.hpp>

#include <bit>
#include <cfenv>
#include <uvlas/core/build_info.hpp>
#endif

#include <boost/multiprecision/cpp_int.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <thread>
#include <tuple>

namespace {
using namespace uvlas;
namespace fixture = test::declaration_fixture;
namespace pg = structure;
using coupling::detail::CasePgChart;
using coupling::detail::CasePgChartLimits;
using coupling::detail::CasePgFlatQuadrature;
using coupling::detail::CasePgFlatQuadratureView;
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

fixture::JsonToken case_with_rules(std::string_view example = "structural_static") {
    auto input = fixture::root(example);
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

io::SiLimits fixture_si_limits(std::stop_token stop = {}) {
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> quotas{};
    quotas.fill(fixture::budget);
    return io::SiLimits{quotas, limits().algebra, std::move(stop)};
}

core::Result<io::SiRequest> fixture_si_request(const io::SiCatalog& catalog,
                                               const io::SiLimits& caps, core::ResourcePlan& memory,
                                               io::SiDiagnostic* diagnostic,
                                               bool changed = false) noexcept {
    return core::guard_entry(
        core::Operation::PrepareModel, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<io::SiRequest> {
            std::vector<io::SiRequirementRow> requirements;
            const auto count = fixture::take(catalog.size());
            for (std::uint64_t i = 0; i < count; ++i) {
                const auto entry = fixture::take(catalog.entry(i));
                requirements.push_back({entry.key,
                                        {io::SiDecimalInput{"1"}, entry.recipe.dimensions},
                                        io::SiDecimalInput{changed && i == 1 ? "2e-25" : "1e-25"},
                                        io::SiDecimalInput{"1e-25"}});
            }
            return io::make_si_request(catalog, requirements, caps, memory, diagnostic);
        });
}

io::SiCase si(const io::SchemaCase& checked, core::ResourcePlan& memory) {
    const auto caps = fixture_si_limits();
    const auto catalog = fixture::take(io::make_si_catalog(checked, caps, memory, nullptr));
    const auto request = fixture::take(fixture_si_request(catalog, caps, memory, nullptr));
    return fixture::take(io::convert_case_to_si(checked, catalog, request, caps, memory, nullptr));
}

io::SiCase si(const fixture::JsonToken& input, core::ResourcePlan& memory) {
    return si(fixture::checked(input), memory);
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
pg::ExactRational own(const Q& value, const pg::PgReferenceLimits& work,
                      core::ResourcePlan& memory) {
    return fixture::take(pg::ExactRational::from_integer_pair(
        numerator(value).str(), denominator(value).str(), work.algebra, memory));
}

template <class Prepare>
auto with_placement_rule(const pg::PgReferenceLimits& work, core::ResourcePlan& memory,
                         std::uint64_t maximum_sources,
                         std::optional<std::uint64_t> maximum_gram_workers, Prepare prepare) {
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
    CasePgChartLimits limits{
        geometry,
        {profile, steps, 128, {}},
        {768, 704},
        {factor, steps},
        {768, 192},
        {profile, steps, {}},
        factor,
        {work.algebra, 10'000, coupling::detail::case_motion_frame_interval_scratch_bytes},
        {factor, 120'000},
        {factor, 1, maximum_sources, 500, 120'000},
        {factor, 512, 960, 140'000},
        100'000};
    if (maximum_gram_workers)
        limits.gram.maximum_workers = *maximum_gram_workers;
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
    const CasePgRuleBinding rule{1, pg::PgVolumeProductRule{plane, plane, depth}};
    return prepare(rule, limits);
}

core::Result<CasePgChart> try_placement_chart(const io::SiCase& input,
                                              const pg::PgReferenceLimits& work,
                                              core::Workspace& workspace,
                                              core::ResourcePlan& memory,
                                              std::uint64_t maximum_sources,
                                              std::optional<std::uint64_t> maximum_gram_workers) {
    return with_placement_rule(work, memory, maximum_sources, maximum_gram_workers,
                               [&](const CasePgRuleBinding& rule, const CasePgChartLimits& limits) {
                                   return coupling::detail::prepare_case_pg_chart(
                                       input, {&rule, 1}, limits, workspace, memory);
                               });
}

CasePgChart prepare_placement_chart(const io::SiCase& input, const pg::PgReferenceLimits& work,
                                    core::Workspace& workspace, core::ResourcePlan& memory,
                                    std::uint64_t maximum_sources = 1,
                                    std::optional<std::uint64_t> maximum_gram_workers = {}) {
    return fixture::take(
        try_placement_chart(input, work, workspace, memory, maximum_sources, maximum_gram_workers));
}

fixture::JsonToken placement_case() {
    auto input = case_with_rules();
    auto& model = input.field("model");
    auto& geometry = model.field("geometry").elements.front();
    geometry.field("frame").set("origin", fixture::json("[1,2,3]"));
    geometry.field("frame").set("rotation", fixture::json("[[0,0,1],[1,0,0],[0,1,0]]"));
    geometry.set("reference_length", fixture::json("2"));
    geometry.set("width", fixture::json(R"({"numerator":"3","denominator":"2"})"));
    geometry.set("skew", fixture::json(R"({"numerator":"1","denominator":"8"})"));
    geometry.field("thickness").set("values", fixture::json("[0.00254,0.00254,0.00254,0.00254]"));
    auto& layers = model.field("shells").elements.front().field("layers").elements;
    auto upper = layers.front();
    layers.front().set("interval", fixture::json(R"([
        {"numerator":"-1","denominator":"1"},{"numerator":"-1","denominator":"3"}
    ])"));
    upper.set("id", fixture::string("2"));
    upper.set("interval", fixture::json(R"([
        {"numerator":"-1","denominator":"3"},{"numerator":"1","denominator":"1"}
    ])"));
    layers.push_back(std::move(upper));
    return input;
}

} // namespace

TEST_CASE("Case chart preparation caps finite Gram workers at both requested limits",
          "[flat-gram-workers][FD-09][N4-08][verification]") {
    const auto run = [](std::string_view case_workers,
                        std::optional<std::uint64_t> caller_workers) {
        auto input = placement_case();
        input.field("resources").set("threads", fixture::json(std::string{case_workers}));
        core::ResourcePlan memory{fixture::budget};
        core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
        auto work = limits();
        work.maximum_scalar_operations = 700'000'000;
        work.maximum_partition_visits = 24'000'000;
        const auto source = si(input, memory);
        const auto chart =
            prepare_placement_chart(source, work, workspace, memory, 1, caller_workers);
        const auto* patch = fixture::take(chart.patch(0));
        const auto rule = patch->fixed_rule();
        REQUIRE(rule);
        REQUIRE(rule->size() >= 4 * 192);
        const auto info = fixture::take(patch->info());
        REQUIRE(info.fixed_rule_workers);
        return *info.fixed_rule_workers;
    };
    const auto available = std::max(1U, std::thread::hardware_concurrency());
    CHECK(run("1", std::nullopt) == 1);
    CHECK(run("2", 4) == std::min(2U, available));
    CHECK(run("4", 2) == std::min(2U, available));
}

TEST_CASE("Case quadrature owns exact positive primary and independent flat-shell rules",
          "[flat-rule][FD-10][N4-05][SI-D02][ST-08][verification][negative]") {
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
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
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

TEST_CASE("Actual static Case trial gives canonical gradient polynomials on every owned volume",
          "[flat-gradient][FD-10][ST-08][N4-06][verification][negative]") {
    const auto input = placement_case();
    core::ResourcePlan memory{fixture::budget};
    const auto source = si(input, memory);
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    const auto bound = fixture::take(chart.static_point_patch(numerics::PatchId{1}, 1));
    const auto& patch = bound.patch();
    const auto& chart_owner = chart.chart();
    const auto shape_id = fixture::take(patch.info()).identity;
    const auto published_reference = patch.reference_coordinates();
    const auto columns = chart_owner.free_columns();
    REQUIRE(columns.size() > 4);
    std::vector<pg::PgCartesianExactPosition> r(columns.size());
    for (std::size_t i = 0; i < r.size(); ++i)
        for (unsigned axis = 0; axis < 3; ++axis)
            r[i][axis] = own(exact(published_reference[static_cast<std::size_t>(columns[i])][axis]),
                             work, memory);
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto i = r.size() - 2 - axis;
        r[i][axis] = own(exact(r[i][axis]) + Q{axis + 1, 80}, work, memory);
    }
    const auto id = fixture::take(chart_owner.identity());
    const auto coordinates = fixture::take(chart_owner.lift({id, r}, work, workspace, memory));
    const pg::PgShellPatchState trial{shape_id, coordinates.values()};
    const auto place =
        fixture::take(pg::detail::PgFlatPlacement::prepare(patch, trial, work, memory));
    const auto* basis = fixture::take(patch.conditioning().reference_basis());
    const auto partition = fixture::take(basis->source());
    const auto volume = fixture::take(partition.partition.volumes());
    REQUIRE(volume.size() == 16);
    const auto layers = fixture::take(partition.partition.layers());
    const std::array<std::array<Q, 3>, 3> queries{{
        {Q{0}, Q{0}, Q{0}},
        {Q{2, 7}, Q{1, 5}, Q{4, 9}},
        {Q{7, 13}, Q{2, 13}, Q{1}},
    }};
    std::size_t nonconstant_terms = 0;
    for (core::Index i = 0; std::cmp_less(i, volume.size()); ++i) {
        const auto canonical = fixture::take(place.gradient(patch, i, work, memory));
        const auto& owned = volume[static_cast<std::size_t>(i)];
        CHECK(canonical.patch == shape_id);
        CHECK(canonical.volume == i);
        CHECK(canonical.triangle == owned.triangle);
        CHECK(canonical.layer == layers[static_cast<std::size_t>(owned.layer)].id);
        REQUIRE(canonical.terms.size() == 165);
        const auto terms = canonical.terms.values();
        for (std::size_t k = 1; k < terms.size(); ++k) {
            const auto order = [](const auto& t) { return std::tuple{t.depth, t.u + t.v, t.u}; };
            CHECK(order(terms[k - 1]) < order(terms[k]));
            if (std::ranges::any_of(terms[k].tensor, [](const auto& t) { return t.sign() != 0; }))
                ++nonconstant_terms;
        }
        for (const auto& x : queries) {
            CAPTURE(i, x);
            std::array<Q, 9> expected{};
            for (const auto& term : terms) {
                const Q monomial =
                    power(x[0], term.u) * power(x[1], term.v) * power(x[2], term.depth);
                for (unsigned component = 0; component < 9; ++component)
                    if (term.tensor[component].sign() != 0)
                        expected[component] += exact(term.tensor[component]) * monomial;
            }
            const auto u = own(x[0], work, memory), v = own(x[1], work, memory),
                       depth = own(x[2], work, memory);
            const auto observed = fixture::take(pg::enclose_pg_shell_patch_point(
                patch, trial, pg::PgReferenceVolumePoint{i, u, v, depth}, work, memory));
            for (unsigned component = 0; component < 9; ++component) {
                CAPTURE(component);
                const auto& entry = observed.deformation_gradient[component];
                CHECK(expected[component] == exact(entry.lower));
                CHECK(expected[component] == exact(entry.upper));
            }
        }
    }
    CHECK(nonconstant_terms > 0);
    // A finite rigid translation has the known deformation gradient I everywhere.
    std::vector<pg::PgCartesianExactPosition> shifted(published_reference.size());
    const std::array<Q, 3> shift{Q{2}, Q{-3}, Q{5}};
    for (std::size_t i = 0; i < shifted.size(); ++i)
        for (unsigned axis = 0; axis < 3; ++axis)
            shifted[i][axis] = own(exact(published_reference[i][axis]) +
                                       shift[axis] * exact(patch.translation()[i]),
                                   work, memory);
    const auto translated = fixture::take(pg::detail::PgFlatPlacement::prepare(
        patch, pg::PgShellPatchState{shape_id, shifted}, work, memory));
    const auto uniform = fixture::take(translated.gradient(patch, 0, work, memory));
    for (std::size_t k = 0; k < uniform.terms.size(); ++k)
        for (unsigned axis = 0; axis < 9; ++axis)
            CHECK(exact(uniform.terms.values()[k].tensor[axis]) == Q{k == 0 && axis % 4 == 0});
    // Stretch or reflect world y relative to the fixed trace Y−2=(Z−3)/8.
    // The exact affine gradient has determinant equal to the stretch.
    const std::array<Q, 2> stretches{{{1025, 1024}, {-1}}};
    for (const auto& stretch : stretches) {
        const Q fixed_part = 1 - stretch;
        for (std::size_t i = 0; i < r.size(); ++i) {
            const auto column = static_cast<std::size_t>(columns[i]);
            const auto& reference = published_reference[column];
            const Q trace_origin =
                (13 * exact(patch.translation()[column]) + exact(reference[2])) / 8;
            r[i][0] = own(exact(reference[0]), work, memory);
            r[i][1] = own(stretch * exact(reference[1]) + fixed_part * trace_origin, work, memory);
            r[i][2] = own(exact(reference[2]), work, memory);
        }
        const auto lifted = fixture::take(chart_owner.lift({id, r}, work, workspace, memory));
        const auto affine = fixture::take(
            pg::detail::PgFlatPlacement::prepare(patch, {shape_id, lifted.values()}, work, memory));
        const std::array<Q, 9> affine_gradient{Q{1},           Q{0}, Q{0}, Q{0}, stretch,
                                               fixed_part / 8, Q{0}, Q{0}, Q{1}};
        for (core::Index i = 0; std::cmp_less(i, volume.size()); ++i) {
            CAPTURE(stretch, i);
            const auto result = fixture::take(affine.gradient(patch, i, work, memory));
            const auto terms = result.terms.values();
            for (std::size_t component = 0; component < affine_gradient.size(); ++component)
                CHECK(exact(terms.front().tensor[component]) == affine_gradient[component]);
            for (const auto& term : terms.subspan(1))
                CHECK(
                    std::ranges::all_of(term.tensor, [](const auto& x) { return x.sign() == 0; }));
            const auto orientation =
                pg::detail::certify_pg_flat_orientation(terms, 0, work, memory);
            if (stretch > 0) {
                REQUIRE(orientation);
                CHECK(orientation.value().subdivisions == 0);
            } else {
                REQUIRE_FALSE(orientation);
                if (!orientation)
                    CHECK(orientation.error().code == core::FailureCode::GeometryInvalid);
            }
        }
    }
    const auto no_volume = place.gradient(patch, -1, work, memory);
    REQUIRE_FALSE(no_volume);
    CHECK(no_volume.error().code == core::FailureCode::InvalidInput);
    auto alien = shape_id;
    alien.bytes.front() ^= std::byte{1};
    const auto stale = pg::detail::PgFlatPlacement::prepare(
        patch, pg::PgShellPatchState{alien, coordinates.values()}, work, memory);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
}

TEST_CASE("Flat Case caps the exact Newton line-search fractions",
          "[flat-line-search][FD-10][N4-05][R-05][negative]") {
    // Physically derive Π(1+α) = ((1+α)²−1)²/8−α, rather than select a test step.
    auto input = case_with_rules();
    auto& policy = input.field("numerics").field("newton");
    policy.set("maximum_line_searches", fixture::json("5"));
    policy.set("minimum_step", fixture::json("0.26"));
    core::ResourcePlan memory{fixture::budget};
    const auto work = limits();
    const auto as_point = [&](const Q& q) -> pg::PgMaterialEnclosure {
        return {own(q, work, memory), own(q, work, memory)};
    };
    const std::array coefficients{as_point(Q{0}), as_point(Q{-1}), as_point(Q{1, 2}),
                                  as_point(Q{1, 2}), as_point(Q{1, 8})};
    const auto slope = as_point(Q{-1});
    auto start = [&](const auto& value) {
        const auto source = si(value, memory);
        const auto before = memory.allocated_bytes();
        pg::PgReferenceCallInfo preparation{};
        auto search = fixture::take(coupling::detail::prepare_case_pg_flat_line_search(
            source, coefficients, slope, work, memory, &preparation));
        CHECK(preparation.scalar_operations == search.preparation_work().scalar_operations + 1);
        CHECK(preparation.allocated_owned_payload_bytes == memory.allocated_bytes() - before);
        return search;
    };

    auto search = start(input);
    const auto before_step = memory.allocated_bytes();
    const auto full = fixture::take(search.next(work, memory));
    CHECK(full.work.scalar_operations > 0);
    CHECK(full.work.allocated_owned_payload_bytes == memory.allocated_bytes() - before_step);
    const auto half = fixture::take(search.next(work, memory));
    CHECK(exact(full.step) == 1);
    CHECK_FALSE(full.sufficient_decrease);
    CHECK(exact(half.step) == Q{1, 2});
    CHECK(exact(half.potential.upper) == Q{-39, 128});
    CHECK(half.sufficient_decrease);
    const auto below = search.next(work, memory);
    REQUIRE_FALSE(below);
    CHECK(below.error().code == core::FailureCode::NonlinearUnconverged);

    policy.set("maximum_line_searches", fixture::json("1"));
    policy.set("minimum_step", fixture::json("0.125"));
    auto single = start(input);
    CHECK(exact(fixture::take(single.next(work, memory)).step) == 1);
    const auto over = single.next(work, memory);
    REQUIRE_FALSE(over);
    CHECK(over.error().code == core::FailureCode::NonlinearUnconverged);

    policy.set("maximum_line_searches", fixture::json("20"));
    policy.set("minimum_step", fixture::json("0.0000001"));
    auto global = start(input);
    Q fraction = 1;
    for (unsigned candidate = 0; candidate < 12; ++candidate) {
        CHECK(exact(fixture::take(global.next(work, memory)).step) == fraction);
        fraction /= 2;
    }
    const auto beyond_n4 = global.next(work, memory);
    REQUIRE_FALSE(beyond_n4);
    CHECK(beyond_n4.error().code == core::FailureCode::NonlinearUnconverged);
}

namespace {
// This tangent has only an x-y cross term. Declare just the x-z zeros,
// leaving y unknown so an unproved zero must keep its enclosure.
class PartialReflection final : public pg::detail::PgFlatResidualZeroCheck {
public:
    [[nodiscard]] core::Result<pg::detail::PgFlatResidualZeroProof>
    certify_zero_virtual_work(pg::PgSparseChartInput input, const pg::PgReferenceLimits&,
                              core::ResourcePlan&, bool classify,
                              pg::detail::PgFlatDirectionScratch&) const override {
        using Parity = pg::detail::PgFlatReflectionParity;
        auto parity = Parity::Unknown;
        if (classify) {
            for (const auto& triple : input.values) {
                if (triple[0].sign() != 0)
                    parity = Parity::Even;
                if (triple[2].sign() != 0)
                    parity = Parity::Odd;
            }
        }
        return pg::detail::PgFlatResidualZeroProof{false, {}, parity};
    }
};

class NativeRankOneTangent final : public pg::detail::PgFlatOriginalTangent {
public:
    NativeRankOneTangent(std::size_t pivot, std::size_t free,
                         const pg::PgSparseChartIdentity& chart, bool asymmetric = false)
        : pivot_(pivot), free_(free), chart_(chart), asymmetric_(asymmetric) {}

    [[nodiscard]] core::Result<core::PlannedBuffer<pg::PgCartesianExactPosition>>
    apply(pg::PgSparseChartInput input, const pg::PgReferenceLimits& work,
          core::ResourcePlan& memory) const override {
        if (input.identity != chart_)
            return std::unexpected(core::Failure{core::FailureCode::StaleGeneration,
                                                 core::Operation::EvaluateStructure});
        auto storage = fixture::take(memory.allocate<pg::PgCartesianExactPosition>(
            static_cast<core::Index>(input.values.size()), core::Operation::EvaluateStructure));
        const Q action = (exact(input.values[pivot_][0]) + 2 * exact(input.values[free_][1])) / 3;
        for (std::size_t i = 0; i < input.values.size(); ++i) {
            for (unsigned axis = 0; axis < 3; ++axis) {
                Q value = exact(input.values[i][axis]);
                if (i == pivot_ && axis == 0)
                    value += action;
                if (i == free_ && axis == 1) {
                    value += 2 * action;
                    if (asymmetric_)
                        value += exact(input.values[free_][0]);
                }
                storage.values()[i][axis] = own(value, work, memory);
            }
        }
        return storage;
    }

private:
    std::size_t pivot_, free_;
    pg::PgSparseChartIdentity chart_;
    bool asymmetric_;
};
} // namespace

TEST_CASE("Flat Case reduces the full tangent and force to exact-work sparse columns",
          "[flat-reduction][SH-D06][N4-05][R-05][negative]") {
    core::ResourcePlan memory{fixture::budget};
    const auto source = si(case_with_rules(), memory);
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto owner = prepare_placement_chart(source, work, workspace, memory);
    const auto& chart = owner.chart();
    const auto id = fixture::take(chart.identity());
    const auto native = static_cast<std::size_t>(fixture::take(chart.original().info()).columns);
    const auto free = chart.free_columns();
    REQUIRE_FALSE(free.empty());
    REQUIRE_FALSE(chart.pivots().empty());
    const auto first_free = static_cast<std::size_t>(free.front());
    const auto size = free.size() * 3;
    // Independent expected identity term is the dot product of original chart
    // directions. The original rank-one term contributes (J^T w)(J^T w)^T/3.
    std::vector<std::vector<Q>> basis(free.size(), std::vector<Q>(native));
    std::vector<pg::PgCartesianExactPosition> direction(free.size());
    for (std::size_t column = 0; column < free.size(); ++column) {
        direction[column][0] = own(Q{1}, work, memory);
        const auto full = fixture::take(chart.tangent({id, direction}, work, workspace, memory));
        for (std::size_t row = 0; row < native; ++row)
            basis[column][row] = exact(full.values()[row][0]);
        direction[column][0] = {};
    }
    const auto signed_pivot = std::ranges::find_if(chart.pivots(), [&](const auto& candidate) {
        const auto native_row = static_cast<std::size_t>(candidate.dependent_column);
        return std::ranges::any_of(basis,
                                   [&](const auto& column) { return column[native_row] < 0; });
    });
    REQUIRE(signed_pivot != chart.pivots().end());
    const auto pivot = static_cast<std::size_t>(signed_pivot->dependent_column);
    std::vector<pg::PgShellCartesianEnclosure> residual(native);
    residual[pivot][0] = {own(Q{1, 7}, work, memory), own(Q{2, 7}, work, memory)};
    residual[first_free][1] = {own(Q{-2, 3}, work, memory), own(Q{-1, 3}, work, memory)};

    const NativeRankOneTangent tangent{pivot, first_free, id};
    const auto plan = pg::detail::PgFlatReductionLimits{work, work, work, size, size * size};
    const auto generation = core::NumericalGeneration{71};
    auto retain_original = plan;
    retain_original.tangent_retention = pg::detail::PgFlatTangentRetention::OriginalEnclosure;
    auto prepared = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
        chart, {id, residual}, tangent, generation, retain_original, workspace, memory));
    const auto reduced = std::move(prepared);
    // The source no longer owns the packed entries.
    CHECK_FALSE(prepared.original_tangent()); // NOLINT(bugprone-use-after-move)
    const auto original = reduced.original_tangent();
    if (!original)
        FAIL("The requested original tangent must be retained");
    CHECK(original->entry_radius.sign() == 0);
    std::size_t lower_slot = 0;
    REQUIRE(reduced.chart() == id);
    REQUIRE(reduced.center().columns() == static_cast<core::Index>(size));
    REQUIRE(reduced.projected_rhs().precision() == core::Precision::TwoWord);
    CHECK(reduced.projected_rhs().generation() == generation);
    const auto& rhs = std::get<numerics::TwoWord<double>>(reduced.projected_rhs().storage());

    auto rank_one = [&](std::size_t row) -> Q {
        if (row % 3 == 0)
            return basis[row / 3][pivot];
        if (row % 3 == 1)
            return 2 * basis[row / 3][first_free];
        return {};
    };
    const auto offsets = reduced.center().column_offsets();
    const auto rows = reduced.center().row_indices();
    const auto centers = reduced.center().values();
    const auto radii = reduced.tangent_radii();
    const auto from_word = [&](double x) {
        return exact(fixture::take(pg::ExactRational::from_binary64(x, work.algebra, memory)));
    };
    for (std::size_t column = 0; column < size; ++column) {
        Q end_a{}, end_b{};
        if (column % 3 == 0) {
            end_a = -basis[column / 3][pivot] / 7;
            end_b = 2 * end_a;
        } else if (column % 3 == 1) {
            end_a = basis[column / 3][first_free] / 3;
            end_b = 2 * end_a;
        }
        CHECK(exact(reduced.original_rhs()[column].lower) == std::min(end_a, end_b));
        CHECK(exact(reduced.original_rhs()[column].upper) == std::max(end_a, end_b));
        const Q stored = from_word(rhs.hi.values()[column]) + from_word(rhs.lo.values()[column]);
        CHECK(abs(stored - (end_a + end_b) / 2) <= Q{1, Z{1} << 102});
        auto slot = static_cast<std::size_t>(offsets[column]);
        const auto end = static_cast<std::size_t>(offsets[column + 1]);
        for (std::size_t row = 0; row < size; ++row) {
            Q expected = rank_one(row) * rank_one(column) / 3;
            if (row % 3 == column % 3) {
                for (std::size_t k = 0; k < native; ++k)
                    expected += basis[row / 3][k] * basis[column / 3][k];
            }
            if (expected == 0)
                continue;
            REQUIRE(slot < end);
            REQUIRE(rows[slot] == static_cast<core::Index>(row));
            const auto center = from_word(centers[slot]);
            const auto radius = from_word(radii[slot]);
            CHECK(abs(expected - center) <= radius);
            if (row >= column) {
                REQUIRE(lower_slot < original->lower_centers.size());
                CHECK(exact(original->lower_centers[lower_slot]) == expected);
                ++lower_slot;
            }
            ++slot;
        }
        CHECK(slot == end);
    }
    CHECK(lower_slot == original->lower_centers.size());
    // Construct the same operator as one upper triangle, independently of
    // the rank-one action above. Every column must survive reuse, including
    // basis directions orthogonal to both selected components.
    const auto component_a = 3 * pivot;
    const auto component_b = 3 * first_free + 1;
    std::vector<pg::detail::PgFlatNativeStiffnessEntry> triangle;
    for (std::size_t j = 0; j < 3 * native; ++j) {
        const auto column = static_cast<core::Index>(j);
        if (j == std::max(component_a, component_b))
            triangle.push_back({static_cast<core::Index>(std::min(component_a, component_b)),
                                column, own(Q{2, 3}, work, memory)});
        const Q diagonal = j == component_a ? Q{4, 3} : (j == component_b ? Q{7, 3} : Q{1});
        triangle.push_back({column, column, own(diagonal, work, memory)});
    }
    const auto triples = static_cast<core::Index>(native);
    auto sparse = fixture::take(
        pg::detail::PgFlatSparseTangent::prepare(id, triples, triangle.size(), memory));
    REQUIRE(sparse.append(0, triples, triangle, work, memory));
    const auto scaled = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
        chart, {id, residual}, sparse, generation, retain_original, workspace, memory));
    // Even two fresh native columns per direction would exceed this budget.
    // It covers both the recycled vectors and exact pivot arithmetic.
    const auto repeated_columns = 2 * size * native * sizeof(pg::PgCartesianExactPosition);
    CHECK(scaled.work().allocated_owned_payload_bytes < repeated_columns);
    CHECK(std::ranges::equal(scaled.center().column_offsets(), offsets));
    CHECK(std::ranges::equal(scaled.center().row_indices(), rows));
    CHECK(std::ranges::equal(scaled.center().values(), centers));
    CHECK(std::ranges::equal(scaled.tangent_radii(), radii));
    const auto canonical = scaled.original_tangent();
    if (!canonical)
        FAIL("Missing original sparse column centers");
    CHECK(std::ranges::equal(canonical->lower_centers, original->lower_centers));
    const auto& same_rhs = std::get<numerics::TwoWord<double>>(scaled.projected_rhs().storage());
    CHECK(std::ranges::equal(rhs.hi.values(), same_rhs.hi.values()));
    CHECK(std::ranges::equal(rhs.lo.values(), same_rhs.lo.values()));
    // All scalar basis directions, including those across a 64-bit mask
    // boundary, are covered by the independent rank-one oracle above.
    REQUIRE(free.size() > 64);
    auto fewer = retain_original;
    --fewer.maximum_nonzeros;
    const auto unchanged = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
        chart, {id, residual}, sparse, generation, fewer, workspace, memory));
    CHECK(unchanged.work().allocated_owned_payload_bytes ==
          scaled.work().allocated_owned_payload_bytes);
    auto enclosed = fixture::take(
        pg::detail::PgFlatSparseTangent::prepare(id, triples, triangle.size(), memory));
    REQUIRE(enclosed.append(0, triples, triangle, work, memory, own(Q{1, 1024}, work, memory)));
    const PartialReflection reflection;
    const auto expected = size * size - 2 * free.size() * free.size();
    const auto projected = fixture::take(
        pg::detail::PgFlatReducedSystem::prepare(chart, {id, residual, &reflection}, enclosed,
                                                 generation, retain_original, workspace, memory));
    REQUIRE(projected.center().values().size() == expected);
    const auto packed = projected.original_tangent();
    if (!packed)
        FAIL("Missing lower triangle of the enclosed tangent");
    CHECK(packed->lower_centers.size() == (expected + size) / 2);
    for (std::size_t col = 0; col < size; ++col) {
        auto slot = static_cast<std::size_t>(projected.center().column_offsets()[col]);
        for (std::size_t row = 0; row < size; ++row) {
            if ((col % 3 == 0 && row % 3 == 2) || (col % 3 == 2 && row % 3 == 0))
                continue;
            REQUIRE(slot < expected);
            REQUIRE(projected.center().row_indices()[slot] == static_cast<core::Index>(row));
            CHECK(projected.tangent_radii()[slot++] > 0);
        }
    }
    fewer.maximum_nonzeros = expected;
    const auto tight = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
        chart, {id, residual, &reflection}, enclosed, generation, fewer, workspace, memory));
    CHECK(tight.work().allocated_owned_payload_bytes ==
          projected.work().allocated_owned_payload_bytes);
    --fewer.maximum_nonzeros;
    const auto short_table = pg::detail::PgFlatReducedSystem::prepare(
        chart, {id, residual, &reflection}, enclosed, generation, fewer, workspace, memory);
    REQUIRE_FALSE(short_table);
    CHECK(short_table.error().code == core::FailureCode::ResourceExceeded);
    // Distinct prime exponents give pairwise coprime Mersenne denominators.
    // They fit separately under the chart limit but their product needs over
    // 9,000 bits. The first free row touches all three Cartesian components.
    constexpr std::array<unsigned, 16> powers{521, 523, 541, 547, 557, 563, 569, 571,
                                              577, 587, 593, 599, 601, 607, 613, 617};
    REQUIRE(size > powers.size());
    std::vector<pg::detail::PgFlatNativeStiffnessEntry> star;
    const auto native_index = [&](std::size_t i) {
        return static_cast<core::Index>(3 * free[i / 3] + static_cast<core::Index>(i % 3));
    };
    std::array<Q, powers.size()> weights;
    for (std::size_t i = 0; i < powers.size(); ++i) {
        weights[i] = Q{1, (Z{1} << powers[i]) - 1};
        const auto a = native_index(0);
        const auto b = native_index(i + 1);
        star.push_back({std::min(a, b), std::max(a, b), own(weights[i], work, memory)});
    }
    std::ranges::sort(star, [](const auto& a, const auto& b) {
        return a.column == b.column ? a.row < b.row : a.column < b.column;
    });
    auto wide =
        fixture::take(pg::detail::PgFlatSparseTangent::prepare(id, triples, star.size(), memory));
    REQUIRE(wide.append(0, triples, star, work, memory));
    // Force the rational tangent fallback as well as the chart fallback.
    // After the first column, retired slots must not leak into empty rows.
    for (const auto& [bits, tangent_bits] :
         {std::pair{8192U, 65536U}, std::pair{65536U, 65536U}, std::pair{65536U, 8192U}}) {
        auto bounded = retain_original;
        bounded.tangent_call.algebra.maximum_value_bits = 4096;
        bounded.tangent_call.algebra.maximum_work_bits = tangent_bits;
        bounded.chart_call.algebra.maximum_value_bits = 4096;
        bounded.chart_call.algebra.maximum_work_bits = bits;
        const auto result = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
            chart, {id, residual}, wide, generation, bounded, workspace, memory));
        const auto retained = result.original_tangent();
        if (!retained)
            FAIL("Missing star matrix in original precision");
        REQUIRE(result.center().values().size() == 2 * powers.size());
        REQUIRE(result.center().column_offsets()[1] == static_cast<core::Index>(powers.size()));
        for (std::size_t i = 0; i < powers.size(); ++i) {
            REQUIRE(result.center().row_indices()[i] == static_cast<core::Index>(i + 1));
            CHECK(exact(retained->lower_centers[i]) == weights[i]);
        }
    }
    const NativeRankOneTangent nonsymmetric{pivot, first_free, id, true};
    const auto bad = pg::detail::PgFlatReducedSystem::prepare(chart, {id, residual}, nonsymmetric,
                                                              generation, plan, workspace, memory);
    REQUIRE_FALSE(bad);
    if (!bad)
        CHECK(bad.error().code == core::FailureCode::InvalidInput);
    auto capped = plan;
    capped.maximum_nonzeros = 0;
    const auto small = pg::detail::PgFlatReducedSystem::prepare(
        chart, {id, residual}, tangent, generation, capped, workspace, memory);
    REQUIRE_FALSE(small);
    if (!small)
        CHECK(small.error().code == core::FailureCode::ResourceExceeded);
}

TEST_CASE("Flat Newton Case retains positive physical scales in original free chart order",
          "[flat-newton-scales][FD-10][N4-05][R-05][negative]") {
    namespace ls = numerics::linear;
    using coupling::detail::prepare_case_pg_flat_newton_policy;
    auto input = placement_case();
    input.field("units").set("mass", fixture::string("t"));
    auto& numerics_input = input.field("numerics");
    auto& scales_input = numerics_input.field("scales").elements;
    scales_input[0].set("targets", fixture::json(R"([{"kind":"shell","id":"1"}])"));
    scales_input[0].set("values", fixture::json("[0.1,0.25,0.5]"));
    scales_input[1].set("values", fixture::json("[0.000125,0.002,0.003]"));
    auto& constraint = scales_input[2].field("constraint");
    constraint.field("position").set("values", fixture::json("[0.125,0.25,0.75]"));
    constraint.set("reaction_force", fixture::json("[0.004,0.005,0.006]"));
    constraint.set("reaction_moment", fixture::json("[0.007,0.008,0.009]"));
    constraint.set("multiplier_work_scale", fixture::json("0.125"));
    auto& linear = numerics_input.field("linear");
    linear.set("backend", fixture::string("sparse_llt"));
    linear.set("maximum_refinements", fixture::json("2"));
    linear.field("backend_memory").set("maximum_bytes", fixture::json("1234567"));
    linear.set("accuracy",
               fixture::json(R"({"absolute":0.1,"relative":0,"backward":0.125,"norm":"l2"})"));
    auto& controls = numerics_input.field("newton");
    controls.set("maximum_iterations", fixture::json("31"));
    controls.set("maximum_line_searches", fixture::json("13"));
    controls.set("absolute", fixture::json("1e-12"));
    controls.set("relative", fixture::json("2e-12"));
    controls.set("correction", fixture::json("3e-12"));
    controls.set("minimum_step", fixture::json("0.26"));

    core::ResourcePlan memory{fixture::budget};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    const auto source = si(input, memory);
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    auto policy = fixture::take(prepare_case_pg_flat_newton_policy(source, chart, work, memory));
    const auto chart_id = fixture::take(chart.chart().identity());
    const ls::Context context{{core::ModelFingerprint{}, core::ModelGeneration{1},
                               core::GeometryGeneration{2}, core::ChartGeneration{3},
                               core::SparsityGeneration{4}, core::NumericalGeneration{5},
                               core::ScaleGeneration{6}, core::PrecisionGeneration{7},
                               core::Precision::Binary64, core::WakePolicyGeneration{8},
                               core::TimeIntervalGeneration{9}, core::BackendGeneration{10}},
                              core::TrialId{1},
                              core::ScopeId{11},
                              core::ScopeId{12},
                              0};
    const auto scales = fixture::take(policy.scales(chart_id, context));
    CHECK(scales.context == context);
    CHECK(std::ranges::equal(policy.original_layout(), chart.chart().original().layout()));
    CHECK(std::ranges::equal(policy.free_columns(), chart.chart().free_columns()));
    REQUIRE(policy.free_columns().size() > 1);
    CHECK(std::cmp_less(policy.free_columns().size(),
                        fixture::take(chart.chart().original().info()).columns));

    const auto order = policy.free_columns().size() * 3;
    REQUIRE(scales.unknown.size() == order);
    REQUIRE(scales.residual.size() == order);
    REQUIRE(scales.unknown_units.size() == order);
    REQUIRE(scales.residual_units.size() == order);
    // 0.1 rounds up to binary64. The stored lower word is the adjacent value below it.
    const std::array expected_position{std::nextafter(0.1, 0.0), 0.25, 0.5};
    const std::array expected_force{0.125, 2.0, 3.0}; // tonne·m/s² to N.
    for (std::size_t i = 0; i < order; ++i) {
        CAPTURE(i);
        CHECK(scales.unknown[i] == expected_position[i % 3]);
        CHECK(scales.residual[i] == expected_force[i % 3]);
        CHECK(scales.unknown_units[i] == ls::UnitDimensions{1, 0, 0, 0, 0, 0, 0});
        CHECK(scales.residual_units[i] == ls::UnitDimensions{1, 1, -2, 0, 0, 0, 0});
    }
    REQUIRE(policy.shell_scales().size() == 1);
    const auto& declared = policy.shell_scales().front();
    CHECK(declared.position_declaration == 0);
    CHECK(declared.force_declaration == 1);
    CHECK(exact(declared.position[0]) == Q{1, 10});
    CHECK(exact(declared.force[0]) == Q{1, 8});
    const auto& support = policy.constraint_scales();
    if (!support)
        FAIL("The case must retain its constraint scales");
    CHECK(exact(support->position[2]) == Q{3, 4});
    CHECK(exact(support->reaction_force[1]) == 5);
    CHECK(exact(support->reaction_moment[2]) == 9);
    CHECK(exact(support->multiplier_work) == 125);
    const auto& nonlinear = policy.newton();
    CHECK(nonlinear.maximum_iterations == 30);
    CHECK(nonlinear.maximum_line_searches == 12);
    CHECK(exact(nonlinear.absolute) == Q{1, 1'000'000'000'000LL});
    CHECK(exact(nonlinear.relative) == Q{1, 500'000'000'000LL});
    CHECK(exact(nonlinear.correction) == Q{3, 1'000'000'000'000LL});
    CHECK(exact(nonlinear.minimum_step) == Q{13, 50});
    CHECK(exact(nonlinear.force_balance_cap) == Q{1, 10'000'000'000LL});
    CHECK(exact(nonlinear.constraint_position_cap) == Q{1, 100'000'000'000LL});

    const auto accuracy = policy.linear_accuracy(core::ObservationId{19}, core::ObservationId{23});
    CHECK(accuracy.norm == ls::Norm::L2);
    CHECK(accuracy.absolute_tolerance == expected_position[0]);
    CHECK(accuracy.relative_tolerance == 0);
    CHECK(accuracy.componentwise_backward_tolerance == 0.125);
    CHECK(accuracy.residual_observation == core::ObservationId{19});
    CHECK(accuracy.backward_observation == core::ObservationId{23});
    const auto linear_limits = policy.linear_limits();
    CHECK(std::cmp_equal(linear_limits.maximum_order, order));
    CHECK(linear_limits.maximum_rhs_columns == 1);
    CHECK(linear_limits.maximum_update_rank == 0);
    CHECK(linear_limits.maximum_refinements == 2);
    const auto budget = linear_limits.backend_memory.selection();
    REQUIRE(std::holds_alternative<ls::EstimateAdmission>(budget));
    CHECK(std::get<ls::EstimateAdmission>(budget).bytes == 1234567);

    auto alien = chart_id;
    alien.bytes.front() ^= std::byte{1};
    const auto stale = policy.scales(alien, context);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    auto second_input = input;
    second_input.field("numerics")
        .field("scales")
        .elements[0]
        .set("values", fixture::json("[1,2,3]"));
    const auto second_source = si(second_input, memory);
    const auto wrong_case = prepare_case_pg_flat_newton_policy(second_source, chart, work, memory);
    REQUIRE_FALSE(wrong_case);
    CHECK(wrong_case.error().code == core::FailureCode::StaleGeneration);

    auto unsupported = input;
    unsupported.field("numerics").field("linear").set("backend", fixture::string("sparse_lu"));
    const auto incompatible =
        prepare_case_pg_flat_newton_policy(si(unsupported, memory), chart, work, memory);
    REQUIRE_FALSE(incompatible);
    CHECK(incompatible.error().code == core::FailureCode::Unsupported);
    unsupported = input;
    unsupported.field("numerics")
        .field("precision")
        .set("returned", fixture::string("binary64_projection"));
    const auto projection =
        prepare_case_pg_flat_newton_policy(si(unsupported, memory), chart, work, memory);
    REQUIRE_FALSE(projection);
    CHECK(projection.error().code == core::FailureCode::Unsupported);
    core::ResourcePlan empty{0};
    const auto unallocated = prepare_case_pg_flat_newton_policy(source, chart, work, empty);
    REQUIRE_FALSE(unallocated);
    CHECK(unallocated.error().code == core::FailureCode::ResourceExceeded);
    CHECK(empty.allocated_bytes() == 0);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    stop.request_stop();
    work.cancellation = stop.get_token();
    const auto cancelled = prepare_case_pg_flat_newton_policy(source, chart, work, memory);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);

    auto zero = input;
    zero.field("numerics").field("scales").elements[1].set("values", fixture::json("[1,0,3]"));
    CHECK_THROWS(fixture::checked(zero));
    const auto moved = std::move(policy);
    CHECK(fixture::take(moved.scales(chart_id, context)).residual.back() == expected_force.back());
}

TEST_CASE("Fixed Case reactions give world wrench on structure from original interval residual",
          "[flat-reaction][R-05][ST-08][FD-09][FD-10][verification][negative]") {
    auto input = placement_case();
    input.field("units").set("length", fixture::string("mm"));
    auto& model = input.field("model");
    auto& geometry = model.field("geometry").elements.front();
    geometry.field("frame").set("origin", fixture::json("[1000,2000,3000]"));
    geometry.set("reference_length", fixture::json("2000"));
    geometry.field("thickness").set("values", fixture::json("[2.54,2.54,2.54,2.54]"));
    model.field("supports").elements.front().set("id", fixture::string("17"));
    auto& observations = input.field("observations").elements;
    auto definition = fixture::fragment("Observation.reaction");
    definition.set("support", fixture::string("17"));
    const auto observe = [&](std::string_view id, std::string_view origin) -> fixture::JsonToken& {
        auto example = definition;
        example.set("id", fixture::string(id));
        example.set("origin", fixture::json(origin));
        return observations.emplace_back(std::move(example));
    };
    observe("6", "[-1250,4500,2125]");
    observe("7", "[0,0,0]");
    observe("9", "[0,0,0]").field("comparison").set("side", fixture::string("left"));
    observe("10", "[-1250,4500,2125]").set("basis", fixture::json(R"({
        "kind":"explicit", "rotation":[[0.6,0,-0.8],[0.8,0,0.6],[0,-1,0]]
    })"));
    observe("11", "[0,0,0]").set("basis", fixture::json(R"({
        "kind":"explicit", "rotation":[[1,0,0],[0,1,0],[0,0,-1]]
    })"));
    core::ResourcePlan memory{fixture::budget};
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto source = si(input, memory);
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    const auto& exact_chart = chart.chart();
    const auto identity = fixture::take(exact_chart.identity());
    const auto bound = fixture::take(chart.shell_reference(numerics::PatchId{1}, 1));
    const auto& patch = bound.patch();
    const auto reference = patch.reference_coordinates();
    const auto free = exact_chart.free_columns();
    REQUIRE_FALSE(free.empty());
    std::vector<pg::PgCartesianExactPosition> independent(free.size());
    for (std::size_t i = 0; i < free.size(); ++i)
        for (std::size_t axis = 0; axis < 3; ++axis)
            independent[i][axis] =
                own(exact(reference[static_cast<std::size_t>(free[i])][axis]), work, memory);
    independent.back()[0] = own(exact(independent.back()[0]) + Q{1, 64}, work, memory);
    const auto accepted =
        fixture::take(exact_chart.lift({identity, independent}, work, workspace, memory));

    // Independently generate the physical force covector by evaluating the
    // conditioned basis at a point on the clamped side. No constraint rows or
    // representative multipliers are used to construct the input or oracle.
    const auto* basis = fixture::take(patch.conditioning().reference_basis());
    const auto partition = fixture::take(basis->source());
    const auto faces = fixture::take(partition.partition.lateral_faces());
    const auto edges = fixture::take(partition.partition.edge_traces());
    const auto sources = fixture::take(partition.partition.sources());
    const auto on_support = [&](const auto& face) {
        return std::ranges::any_of(edges, [&](const auto& edge) {
            const auto* named = std::get_if<pg::PgPartitionNamedSource>(
                &sources[static_cast<std::size_t>(edge.source)].descriptor);
            return edge.edge == face.edge && named != nullptr && named->boundary == 0;
        });
    };
    const auto face = std::ranges::find_if(faces, on_support);
    REQUIRE(face != faces.end());
    const auto three_eighths = own(Q{3, 8}, work, memory);
    const auto half = own(Q{1, 2}, work, memory);
    const std::array<pg::PgReferencePoint, 1> query{
        pg::PgReferenceLateralPoint{face - faces.begin(), three_eighths, half}};
    const auto evaluated = fixture::take(patch.evaluate_reference(query, work, memory));
    const auto& p = evaluated.points.values().front();
    CHECK(exact(p.g) == 1);
    CHECK(exact(p.s) == 0);
    const Q t = exact(p.t), zeta = exact(p.zeta);
    // Geometry of placement_case() in world axes after the exact cyclic rotation.
    const std::array<Q, 3> point{1 + Q{127, 100'000} * zeta, 2 + t / 4, 3 + 2 * t};
    const std::array<Q, 3> force{Q{-2}, Q{3}, Q{5}};
    const std::array<Q, 3> origin{Q{-5, 4}, Q{9, 2}, Q{17, 8}};
    const auto make_point = [&](const auto& values) {
        return pg::PgCartesianExactPosition{own(values[0], work, memory),
                                            own(values[1], work, memory),
                                            own(values[2], work, memory)};
    };
    std::vector<pg::PgShellCartesianEnclosure> residual(reference.size());
    for (std::size_t i = 0; i < residual.size(); ++i) {
        const auto& shape = evaluated.columns.values()[i].value;
        const Q n = exact(shape.rational) + exact(shape.radical);
        for (unsigned axis = 0; axis < 3; ++axis)
            residual[i][axis] = {own(n * force[axis], work, memory),
                                 own(n * force[axis], work, memory)};
    }
    // A nonzero and uncertain original free-row residual has no support work.
    auto& unrelated = residual[static_cast<std::size_t>(free.back())][1];
    unrelated.lower = own(exact(unrelated.lower) - 101, work, memory);
    unrelated.upper = own(exact(unrelated.upper) + 37, work, memory);

    using coupling::detail::CasePgFlatReaction;
    using coupling::detail::CasePgFlatReactionObservation;
    constexpr pg::PgConstraintId support{17};
    const pg::PgRigidSupportLimits preparation{work, work, 1'000};
    const auto chart_input = pg::PgSparseChartInput{identity, accepted.values()};
    const auto original = pg::detail::PgFlatOriginalResidual{identity, residual};
    const auto prepare_reaction = [&](std::uint64_t id) {
        return CasePgFlatReactionObservation::prepare(source, chart, core::ObservationId{id},
                                                      preparation, workspace, memory);
    };
    const auto check_origin = [&](std::uint64_t id, const auto& o) {
        auto observation = fixture::take(prepare_reaction(id));
        const auto result = fixture::take(
            observation.recover(chart, chart_input, original, work, workspace, memory));
        CHECK(result.id == core::ObservationId{id});
        REQUIRE(chart.static_source());
        CHECK(result.source.source == chart.static_source()->source);
        CHECK(result.chart == identity);
        CHECK(result.support == support);
        for (unsigned a = 0; a < 3; ++a) {
            const auto b = (a + 1) % 3, c = (a + 2) % 3;
            const Q moment = (point[b] - o[b]) * force[c] - (point[c] - o[c]) * force[b];
            CHECK(exact(observation.origin_metres()[a]) == o[a]);
            CHECK(exact(result.values[a].lower) == force[a]);
            CHECK(exact(result.values[a].upper) == force[a]);
            CHECK(exact(result.values[a + 3].lower) == moment);
            CHECK(exact(result.values[a + 3].upper) == moment);
        }
        return observation;
    };
    const auto observation = check_origin(6, origin);
    static_cast<void>(check_origin(7, std::array<Q, 3>{}));
    const auto reject = [](const auto& result, core::FailureCode expected) {
        REQUIRE_FALSE(result);
        if (!result)
            CHECK(result.error().code == expected);
    };
    for (const auto invalid : {1U, 9U})
        reject(prepare_reaction(invalid), core::FailureCode::Unsupported);
    reject(prepare_reaction(11), core::FailureCode::GeometryInvalid);
    const auto rotated = fixture::take(prepare_reaction(10));
    const auto axes_result =
        fixture::take(rotated.recover(chart, chart_input, original, work, workspace, memory));
    const auto check_axes = [&](const auto& local, const auto& global) {
        for (const auto first : {0U, 3U}) {
            const auto& x = global.values[first];
            const auto& y = global.values[first + 1];
            const auto& z = global.values[first + 2];
            const auto& values = local.values;
            CHECK(exact(values[first].lower) == (3 * exact(x.lower) + 4 * exact(y.lower)) / 5);
            CHECK(exact(values[first].upper) == (3 * exact(x.upper) + 4 * exact(y.upper)) / 5);
            CHECK(exact(values[first + 1].lower) == -exact(z.upper));
            CHECK(exact(values[first + 1].upper) == -exact(z.lower));
            CHECK(exact(values[first + 2].lower) == (-4 * exact(x.upper) + 3 * exact(y.lower)) / 5);
            CHECK(exact(values[first + 2].upper) == (-4 * exact(x.lower) + 3 * exact(y.upper)) / 5);
        }
    };
    const auto global_result =
        fixture::take(observation.recover(chart, chart_input, original, work, workspace, memory));
    check_axes(axes_result, global_result);
    // Five nonzero coefficients, a product and a sum for each endpoint of
    // each of two vectors. A rejected transform must preserve the observer.
    REQUIRE(axes_result.work.scalar_operations == global_result.work.scalar_operations + 40);
    auto bounded_axes = work;
    bounded_axes.maximum_scalar_operations = axes_result.work.scalar_operations - 1;
    reject(rotated.recover(chart, chart_input, original, bounded_axes, workspace, memory),
           core::FailureCode::ResourceExceeded);
    bounded_axes.maximum_scalar_operations = axes_result.work.scalar_operations;
    check_axes(fixture::take(
                   rotated.recover(chart, chart_input, original, bounded_axes, workspace, memory)),
               global_result);
    reject(prepare_reaction(99), core::FailureCode::InvalidInput);
    const Q small{63, 64}, large{33, 32};
    for (std::size_t i = 0; i < residual.size(); ++i) {
        const auto& shape = evaluated.columns.values()[i].value;
        const Q n = exact(shape.rational) + exact(shape.radical);
        for (unsigned a = 0; a < 3; ++a) {
            const Q f = n * force[a];
            residual[i][a] = {own(f * (f < 0 ? large : small), work, memory),
                              own(f * (f < 0 ? small : large), work, memory)};
        }
    }
    const auto uncertain =
        fixture::take(observation.recover(chart, chart_input, original, work, workspace, memory));
    check_axes(
        fixture::take(rotated.recover(chart, chart_input, original, work, workspace, memory)),
        uncertain);
    for (unsigned a = 0; a < 3; ++a) {
        const auto b = (a + 1) % 3, c = (a + 2) % 3;
        const Q moment = (point[b] - origin[b]) * force[c] - (point[c] - origin[c]) * force[b];
        const auto check = [&](const auto& bounds, const Q& value) {
            CHECK(exact(bounds.lower) <= value * (value < 0 ? large : small));
            CHECK(exact(bounds.upper) >= value * (value < 0 ? small : large));
        };
        check(uncertain.values[a], force[a]);
        check(uncertain.values[a + 3], moment);
    }

    std::vector<pg::PgCartesianExactPosition> invalid(reference.size());
    const auto moved_support =
        observation.recover(chart, {identity, invalid}, original, work, workspace, memory);
    REQUIRE_FALSE(moved_support);
    CHECK(moved_support.error().code == core::FailureCode::GeometryInvalid);
    auto stale_id = identity;
    stale_id.bytes.front() ^= std::byte{1};
    const auto stale = observation.recover(chart, {stale_id, accepted.values()}, original, work,
                                           workspace, memory);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    reject(observation.recover(chart, chart_input, {stale_id, residual}, work, workspace, memory),
           core::FailureCode::StaleGeneration);
    auto foreign_input = input;
    foreign_input.field("observations").elements[1].set("origin", fixture::json("[1,2,3]"));
    const auto foreign = si(foreign_input, memory);
    reject(CasePgFlatReactionObservation::prepare(foreign, chart, core::ObservationId{6},
                                                  preparation, workspace, memory),
           core::FailureCode::StaleGeneration);
    const auto foreign_chart = prepare_placement_chart(foreign, work, workspace, memory);
    REQUIRE(fixture::take(foreign_chart.chart().identity()) == identity);
    reject(observation.recover(foreign_chart, chart_input, original, work, workspace, memory),
           core::FailureCode::StaleGeneration);
    auto shifted_time = input;
    for (auto& item : shifted_time.field("observations").elements)
        item.field("comparison").set("window", fixture::json("[1,1]"));
    const auto time_case = si(shifted_time, memory);
    const auto time_chart = prepare_placement_chart(time_case, work, workspace, memory);
    reject(CasePgFlatReactionObservation::prepare(time_case, time_chart, core::ObservationId{6},
                                                  preparation, workspace, memory),
           core::FailureCode::Unsupported);

    auto& supports = input.field("model").field("supports").elements;
    auto alias = supports.front();
    alias.set("id", fixture::string("29"));
    supports.push_back(std::move(alias));
    const auto ambiguous = prepare_placement_chart(si(input, memory), work, workspace, memory, 2);
    const auto rejected = CasePgFlatReaction::prepare(ambiguous, support, make_point(origin),
                                                      preparation, workspace, memory);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().code == core::FailureCode::InvalidInput);
}

namespace {
enum class FlatCaseTrialCheck : std::uint8_t { Loaded, Unloaded, ObservationOwners, Native };

void verify_observation_owners(const coupling::detail::CasePgFlatEquilibriumAccepted& first,
                               const coupling::detail::CasePgFlatEquilibriumAccepted& second,
                               const pg::PgReferenceLimits& work, core::ResourcePlan& memory) {
    using namespace coupling::detail;
    const auto& first_id = first.identity();
    const auto& second_id = second.identity();
    CHECK(first_id.source.source == second_id.source.source);
    CHECK(first_id.source.contract_revision == second_id.source.contract_revision);
    CHECK(first_id.source.representation_revision == second_id.source.representation_revision);
    CHECK(first_id.chart == second_id.chart);
    CHECK(first_id.context == second_id.context);
    CHECK(std::ranges::equal(first.iterate().placement().values,
                             second.iterate().placement().values));
    const auto first_observations = first.observations();
    const auto second_observations = second.observations();
    REQUIRE(first_observations.size() == second_observations.size());
    for (std::size_t i = 0; i < first_observations.size(); ++i) {
        const auto& left = first_observations[i];
        const auto& right = second_observations[i];
        CHECK(left.id == right.id);
        CHECK(left.kind == right.kind);
        for (std::size_t k = 0; k < left.values.size(); ++k) {
            CHECK(left.values[k].lower == right.values[k].lower);
            CHECK(left.values[k].upper == right.values[k].upper);
        }
    }

    std::array<std::optional<CasePgFlatObservationReference>, 3> reference;
    reference[0].emplace();
    const auto compare = [&](const auto& accepted, const auto& owner) {
        return accepted.compare_observation(owner, core::ObservationId{1},
                                            CasePgFlatObservationKind::Displacement, reference,
                                            work, memory);
    };
    for (const auto* accepted : {&first, &second}) {
        const auto own = fixture::take(compare(*accepted, accepted->identity()));
        const auto& component = own[0];
        if (!component)
            FAIL("The selected displacement must be compared for either owner");
        CHECK(component->error_upper.sign() == 0);
        CHECK(component->within_case_tolerance);
        CHECK(component->within_fixed_tolerance);
    }
    const auto assert_crossed = [&](const auto& accepted, const auto& other) {
        const auto result = compare(accepted, other);
        CHECK_FALSE(result);
        if (!result)
            CHECK(result.error().code == core::FailureCode::StaleGeneration);
    };
    assert_crossed(first, second_id);
    assert_crossed(second, first_id);
}

void verify_momentum_block(const CasePgChart& owner,
                           std::span<const coupling::detail::CasePgFlatTrialPatch> patches,
                           const coupling::detail::CasePgFlatTrialLimits& caps,
                           core::Workspace& workspace, core::ResourcePlan& memory,
                           const Q& endpoint, const Q& applied_work) {
    using namespace coupling::detail;
    const auto& work = caps.arithmetic;
    const auto& chart = owner.chart();
    const auto id = fixture::take(chart.identity());
    const auto reference = patches.front().bound.patch().reference_coordinates();
    const auto free = chart.free_columns();
    const auto field = [&](const Q& amplitude, bool position) {
        std::vector<pg::PgCartesianExactPosition> values(free.size());
        for (std::size_t i = 0; i < free.size(); ++i) {
            const auto& point = reference[static_cast<std::size_t>(free[i])];
            values[i][0] = own(amplitude * exact(point[0]), work, memory);
            if (position)
                for (std::size_t axis = 1; axis < 3; ++axis)
                    values[i][axis] = own(exact(point[axis]), work, memory);
        }
        return values;
    };
    // Stretch 1+2t+3t^2 with endpoint offsets of 1/64 and 1/16.
    // Deliberately leave a nonzero kinematic residual. The correction
    // perturbs position and velocity independently, with slopes 1 and 2.
    const Q lambda{65, 64};
    const auto q = field(lambda, true), qp = field(Q{3, 4}, true), qo = field(2, true);
    const auto up = field(-1, false), uo = field(-4, false);
    auto u = field(Q{33, 16}, false);
    const auto dq = field(1, false);
    auto du = field(2, false);
    for (std::size_t i = 0; i < free.size(); ++i) {
        const auto x = exact(dq[i][0]);
        u[i][1] = own(x, work, memory);
        u[i][2] = own(-x, work, memory);
        du[i][1] = own(3 * x, work, memory);
        du[i][2] = own(-3 * x, work, memory);
    }
    const auto now = own(endpoint, work, memory), last = own(endpoint - Q{1, 2}, work, memory),
               older = own(endpoint - 1, work, memory);
    const PgFlatBdf2Step step{{now, {id, q}, {id, u}},
                              {last, {id, qp}, {id, up}},
                              {older, {id, qo}, {id, uo}},
                              {id, dq},
                              {id, du}};
    const PgFlatMomentumLimits limits{work, work, caps, work};
    const auto result =
        fixture::take(evaluate_pg_flat_momentum(owner, patches, step, limits, workspace, memory));
    REQUIRE(result.chart == id);
    REQUIRE(result.kinematic.size() == free.size());
    REQUIRE(result.delta_kinematic.size() == free.size());
    REQUIRE(result.delta_newtons.independent_force.size() == free.size());
    REQUIRE(result.original_newtons.size() == reference.size());
    const std::array<Q, 3> kinematic{Q{-1, 64}, -1, 1}, delta{1, -3, 3};
    std::array<Q, 3> reduced{}, lower{}, upper{};
    for (std::size_t i = 0; i < free.size(); ++i)
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto probe = exact(dq[i][0]);
            CHECK(exact(result.kinematic.values()[i][axis]) == probe * kinematic[axis]);
            CHECK(exact(result.delta_kinematic.values()[i][axis]) == probe * delta[axis]);
            reduced[axis] +=
                probe * exact(result.delta_newtons.independent_force.values()[i][axis]);
        }
    for (std::size_t i = 0; i < reference.size(); ++i) {
        const auto x = exact(reference[i][0]);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& item = result.original_newtons.values()[i][axis];
            lower[axis] += x * exact(x < 0 ? item.upper : item.lower);
            upper[axis] += x * exact(x < 0 ? item.lower : item.upper);
        }
    }
    // Integral rho*x^2 dV = 1/30, strain energy = (lambda^2-1)^2/2.
    // D_h v = (6+3/16,3,-3), delta D_h v = (6,9,-9); traction work is known.
    const std::array<Q, 3> expected{
        Q{99, 16} / 30 + 2 * lambda * (lambda * lambda - 1) - applied_work, Q{1, 10}, Q{-1, 10}};
    const std::array<Q, 3> tangent{Q{6, 30} + 6 * lambda * lambda - 2, Q{3, 10}, Q{-3, 10}};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        CAPTURE(axis);
        CHECK(lower[axis] <= expected[axis]);
        CHECK(expected[axis] <= upper[axis]);
        CHECK(upper[axis] - lower[axis] < Q{1, 1'000'000'000});
        CHECK(reduced[axis] == tangent[axis]);
    }

    const auto recover = [&](const PgFlatBdf2Step& trial, const pg::PgReferenceLimits& budget,
                             core::ResourcePlan& plan) {
        return PgFlatBdf2Correction::solve(owner, trial.current, trial.previous, trial.older,
                                           trial.delta_position, budget, plan);
    };
    core::ResourcePlan tiny{0};
    const auto short_memory = recover(step, work, tiny);
    REQUIRE_FALSE(short_memory);
    CHECK(short_memory.error().code == core::FailureCode::ResourceExceeded);
    const auto correction = fixture::take(recover(step, work, memory));
    const auto solved = correction.step();
    const auto dynamic =
        fixture::take(evaluate_pg_flat_momentum(owner, patches, solved, limits, workspace, memory));
    std::array<Q, 3> action{};
    const std::array<Q, 3> increment{Q{191, 64}, -1, 1};
    for (std::size_t i = 0; i < free.size(); ++i)
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto probe = exact(dq[i][0]);
            const auto value = exact(solved.delta_velocity.values[i][axis]);
            CHECK(value == probe * increment[axis]);
            const Q updated = 3 * (exact(q[i][axis]) + exact(dq[i][axis])) -
                              4 * exact(qp[i][axis]) + exact(qo[i][axis]);
            CHECK(exact(u[i][axis]) + value == updated);
            CHECK(exact(dynamic.kinematic.values()[i][axis]) +
                      exact(dynamic.delta_kinematic.values()[i][axis]) ==
                  0);
            action[axis] +=
                probe * exact(dynamic.delta_newtons.independent_force.values()[i][axis]);
        }
    const std::array<Q, 3> expected_action{Q{191, 640} + 6 * lambda * lambda - 2, Q{-1, 10},
                                           Q{1, 10}};
    CHECK(action == expected_action);
    const auto reject = [&](const PgFlatBdf2Step& candidate, const PgFlatMomentumLimits& budget,
                            core::FailureCode code) {
        const auto failure =
            evaluate_pg_flat_momentum(owner, patches, candidate, budget, workspace, memory);
        REQUIRE_FALSE(failure);
        CHECK(failure.error().code == code);
    };
    auto foreign = step;
    foreign.older.velocity_metres_per_second.identity.bytes.front() ^= std::byte{1};
    reject(foreign, limits, core::FailureCode::StaleGeneration);
    const auto stale = recover(foreign, work, memory);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    auto short_step = step;
    short_step.delta_velocity.values = std::span{du}.first(1);
    reject(short_step, limits, core::FailureCode::InvalidInput);
    reject({step.current, step.older, step.previous, step.delta_position, step.delta_velocity},
           limits, core::FailureCode::InvalidInput);
    reject({step.previous, step.current, step.older, step.delta_position, step.delta_velocity},
           limits, core::FailureCode::InvalidInput);
    auto exhausted = limits;
    exhausted.assembly.maximum_scalar_operations = 0;
    reject(step, exhausted, core::FailureCode::ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC request_stop.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    auto cancelled = limits;
    cancelled.assembly.cancellation = stop.get_token();
    reject(step, cancelled, core::FailureCode::Cancelled);
    const auto stopped = recover(step, cancelled.assembly, memory);
    REQUIRE_FALSE(stopped);
    CHECK(stopped.error().code == core::FailureCode::Cancelled);
}

constexpr std::uint64_t maximum_order = 384;
fixture::JsonToken flat_trial_document(FlatCaseTrialCheck check) {
    const bool unloaded =
        check != FlatCaseTrialCheck::Loaded && check != FlatCaseTrialCheck::Native;
    auto input = case_with_rules();
    input.field("numerics").field("linear").set("backend", fixture::string("sparse_llt"));
    if (unloaded) {
        // Admit the sparse backend's published forecast for any pattern at this order.
        constexpr auto forecast = 1024 * maximum_order * maximum_order + 512 * maximum_order;
        input.field("numerics")
            .field("linear")
            .field("backend_memory")
            .set("maximum_bytes", fixture::json(std::to_string(forecast)));
    }
    input.field("numerics").field("newton").set("relative", fixture::json("0"));
    auto& observed_point = input.field("observations").elements.front();
    observed_point.set("quantity", fixture::string("displacement"));
    observed_point.field("point").set("coordinates", fixture::json("[0.75,0.25,0.5]"));
    if (unloaded) {
        auto& budget = observed_point.field("budget");
        budget.set("absolute", fixture::json("[0.0625,0.0625,0.0625]"));
        budget.set("relative", fixture::json("[0.03125,0.03125,0.03125]"));
        budget.set("scale", fixture::json("[2,2,1]"));
        auto reaction = fixture::fragment("Observation.reaction");
        reaction.set("id", fixture::string("2"));
        reaction.set("origin", fixture::json("[0.125,-0.25,0.5]"));
        for (auto& group : reaction.field("budget").field("groups").elements) {
            if (group.field("kind").wire() == R"("newton")") {
                group = fixture::json(R"({"status":"required","kind":"newton","covers":["newton"],
                    "absolute":[1e-14,1e-14,1e-14,1e-14,1e-14,1e-14],
                    "relative":[1e-14,1e-14,1e-14,1e-14,1e-14,1e-14]})");
            }
        }
        input.field("observations").elements.push_back(std::move(reaction));
        if (check == FlatCaseTrialCheck::ObservationOwners)
            input.field("output")
                .field("observations")
                .set("observations", fixture::json(R"(["2","1"])"));
    }
    auto& model = input.field("model");
    model.field("materials").elements.front().set("young", fixture::json("200"));
    model.field("materials").elements.front().set("poisson", fixture::json("0"));
    model.field("materials").elements.front().set("density", fixture::json("5"));
    model.field("geometry")
        .elements.front()
        .field("thickness")
        .set("values", fixture::json("[0.02,0.02,0.02,0.02]"));
    auto loads = fixture::json(R"([{
            "kind":"traction", "id":"1",
            "region":{"target":{"kind":"shell","id":"1"},"kind":"edge",
                      "geometry":"1","boundary":1,"side":"interior"},
            "frame":"world", "area":"reference",
            "spatial":{"kind":"constant","value":[2,0,0]},
            "multiplier":{"kind":"constant","value":[1]}
        }])");
    if (check == FlatCaseTrialCheck::ObservationOwners)
        loads = fixture::json("[]");
    else if (unloaded)
        loads.elements.front().field("spatial").set("value", fixture::json("[0,0,0]"));
    model.field("shells").elements.front().set("loads", std::move(loads));
    return input;
}

void verify_static_csv(const io::SiCase& source,
                       const coupling::detail::CasePgFlatEquilibriumAccepted& accepted,
                       const pg::PgReferenceLimits& work) {
    using coupling::detail::encode_flat_observations;
    core::ResourcePlan plan{fixture::budget};
    auto stopped = work;
    stopped.cancellation = partition_test::requested_stop_token();
    const auto cancelled = encode_flat_observations(source, accepted, 19, stopped, plan);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);
    core::ResourcePlan empty{0};
    const auto no_memory = encode_flat_observations(source, accepted, 19, work, empty);
    REQUIRE_FALSE(no_memory);
    CHECK(no_memory.error().code == core::FailureCode::ResourceExceeded);
    const auto other = flat_trial_document(FlatCaseTrialCheck::Loaded);
    const auto unrelated = si(other, plan);
    const auto stale = encode_flat_observations(unrelated, accepted, 19, work, plan);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    const auto csv = fixture::take(encode_flat_observations(source, accepted, 19, work, plan));
    std::string_view text(csv.values().data(), csv.values().size());
    REQUIRE(text.find("\r\n") != text.npos);
    text.remove_prefix(text.find("\r\n") + 2);
    for (const std::size_t i : std::array<std::size_t, 9>{3, 4, 5, 6, 7, 8, 0, 1, 2}) {
        const auto expected = std::string("0,0,19,0,") + (i < 3 ? "1," : "2,") +
                              std::to_string(i < 3 ? i : i - 3) + "," +
                              (i < 3   ? "displacement,m,world,/observations/0/point"
                               : i < 6 ? "reaction_force,N,world,/observations/1/origin"
                                       : "reaction_moment,N*m,world,/observations/1/origin");
        const auto line = expected + ",,none,two_word,0,0,0,0\r\n";
        REQUIRE(text.starts_with(line));
        text.remove_prefix(line.size());
    }
    CHECK(text.empty());
}

void verify_flat_case_trial(FlatCaseTrialCheck check) {
    using namespace coupling::detail;
    const bool unloaded =
        check != FlatCaseTrialCheck::Loaded && check != FlatCaseTrialCheck::Native;
    const auto input = flat_trial_document(check);
    core::ResourcePlan memory{fixture::budget};
    const auto source = si(input, memory);
    auto work = limits();
    work.maximum_scalar_operations = 700'000'000;
    work.maximum_partition_visits = 20'000'000;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    const auto& exact_chart = chart.chart();
    const auto id = fixture::take(exact_chart.identity());
    const auto rules = fixture::take(CasePgFlatQuadrature::prepare(source, work, memory));
    const auto lateral_caps = CasePgLateralTractionLimits{work, 4, 64, 64, 64, 4096};
    const auto width = own(Q{1, 1'000'000'000}, work, memory);
    const CasePgLateralTractionAccuracy traction_accuracy{
        128, width, CasePgLateralTractionSumMode::ExactFlatWhenRational};
    const auto missing =
        CasePgFlatPreparedPatch::prepare(source, chart, numerics::PatchId{99}, 1, rules, work,
                                         traction_accuracy, lateral_caps, memory);
    REQUIRE_FALSE(missing);
    CHECK(missing.error().code == core::FailureCode::InvalidInput);
    const auto prepared = fixture::take(
        CasePgFlatPreparedPatch::prepare(source, chart, numerics::PatchId{1}, 1, rules, work,
                                         traction_accuracy, lateral_caps, memory));
    const std::array inputs{prepared.trial_input()};
    const auto& bound = inputs.front().bound;
    const auto& elastic = inputs.front().elasticity;
    const auto& force = inputs.front().force;
    const auto reference = bound.patch().reference_coordinates();
    const auto caps = CasePgFlatTrialLimits{work, work, 32, 10};
    auto context = sparse_test::context();
    context.time = 0;
    const sparse_test::Evaluator evaluator;
    const CasePgFlatEquilibriumLinear linear{context,
                                             core::RhsGeneration{10},
                                             core::NumericalGeneration{11},
                                             core::NumericalGeneration{12},
                                             core::ObservationId{30},
                                             core::ObservationId{31},
                                             evaluator};
    const auto order = 3 * reference.size();
    if (unloaded) {
        REQUIRE(order <= maximum_order);
        const CasePgFlatEquilibriumLimits run{caps,
                                              {work, work, 128},
                                              {work, work, work, order, order * order},
                                              order * (order + 1) / 2};
        const auto solved = solve_case_pg_flat_equilibrium(source, chart, inputs, {}, linear, run,
                                                           workspace, memory);
        INFO((solved ? -1 : static_cast<int>(solved.error().code)));
        REQUIRE(solved);
        const auto* stopped = std::get_if<CasePgFlatEquilibriumUnconverged>(&*solved);
        INFO((stopped ? static_cast<int>(stopped->failure.code) : -1));
        INFO((stopped ? static_cast<int>(stopped->stage) : -1));
        const auto* accepted = std::get_if<CasePgFlatEquilibriumAccepted>(&*solved);
        REQUIRE(accepted);
        CHECK(accepted->identity().context.trial == context.trial);
        CHECK(accepted->convergence().converged());
        CHECK(accepted->convergence().exact_zero_correction);
        CHECK(accepted->iterate().placement().identity == id);
        CHECK(std::ranges::equal(accepted->iterate().placement().values, reference));
        if (check == FlatCaseTrialCheck::ObservationOwners) {
            verify_static_csv(source, *accepted, work);
            core::ResourcePlan second_memory{fixture::budget};
            core::Workspace second_workspace{core::PlannedBuffer<std::byte>{}};
            const auto second_source = si(input, second_memory);
            const auto second_chart =
                prepare_placement_chart(second_source, work, second_workspace, second_memory);
            const auto second_rules =
                fixture::take(CasePgFlatQuadrature::prepare(second_source, work, second_memory));
            const auto second_patch = fixture::take(CasePgFlatPreparedPatch::prepare(
                second_source, second_chart, numerics::PatchId{1}, 1, second_rules, work,
                traction_accuracy, lateral_caps, second_memory));
            const std::array second_inputs{second_patch.trial_input()};
            const auto second_solve = fixture::take(
                solve_case_pg_flat_equilibrium(second_source, second_chart, second_inputs, {},
                                               linear, run, second_workspace, second_memory));
            const auto* second = std::get_if<CasePgFlatEquilibriumAccepted>(&second_solve);
            REQUIRE(second);
            CHECK(second->convergence().exact_zero_correction);
            verify_observation_owners(*accepted, *second, work, memory);
            return;
        }
        const auto target_shell = numerics::PatchId{1};
        const auto* basis = fixture::take(bound.patch().conditioning().reference_basis());
        const auto ref = fixture::take(basis->source());
        const auto volumes = fixture::take(ref.partition.volumes());
        const auto third = own(Q{1, 3}, work, memory), half = own(Q{1, 2}, work, memory);
        std::vector<pg::PgOwnedDiscreteVolumePoint> material_rule;
        material_rule.reserve(volumes.size());
        for (std::size_t i = 0; i < volumes.size(); ++i) {
            material_rule.push_back({static_cast<core::Index>(i), own(Q{1, 3}, work, memory),
                                     own(Q{1, 3}, work, memory), own(Q{1, 2}, work, memory),
                                     own(Q{1, 8}, work, memory)});
        }
        const auto material =
            fixture::take(CasePgShellVolume::prepare(source, bound, material_rule, work, memory));
        const auto observed_stress = fixture::take(accepted->recover_volume_stress(
            accepted->identity(), source, chart, material, target_shell, core::LayerId{1},
            {0, third, third, half}, work, memory));
        CHECK(observed_stress.layer == core::LayerId{1});
        CHECK(observed_stress.patch == fixture::take(bound.patch().info()).identity);
        for (const auto& cauchy : observed_stress.stress.cauchy_world_pascal) {
            CHECK(cauchy.lower.sign() == 0);
            CHECK(cauchy.upper.sign() == 0);
        }
        auto wrong_stress_state = accepted->identity();
        wrong_stress_state.context.trial = core::TrialId{999};
        const auto stale_stress = accepted->recover_volume_stress(
            wrong_stress_state, source, chart, material, target_shell, core::LayerId{1},
            {0, third, third, half}, work, memory);
        REQUIRE_FALSE(stale_stress);
        CHECK(stale_stress.error().code == core::FailureCode::StaleGeneration);
        const auto absent_shell = accepted->recover_volume_stress(
            accepted->identity(), source, chart, material, numerics::PatchId{999}, core::LayerId{1},
            {0, third, third, half}, work, memory);
        REQUIRE_FALSE(absent_shell);
        CHECK(absent_shell.error().code == core::FailureCode::InvalidInput);

        auto stress_budget = work;
        stress_budget.maximum_partition_visits = 1;
        const auto refused_stress = accepted->recover_volume_stress(
            accepted->identity(), source, chart, material, target_shell, core::LayerId{1},
            {0, third, third, half}, stress_budget, memory);
        REQUIRE_FALSE(refused_stress);
        CHECK(refused_stress.error().code == core::FailureCode::ResourceExceeded);
        const auto free_columns = exact_chart.free_columns();
        std::vector<pg::PgCartesianExactPosition> extension(free_columns.size());
        for (std::size_t i = 0; i < extension.size(); ++i)
            extension[i][0] =
                own(exact(reference[static_cast<std::size_t>(free_columns[i])][0]), work, memory);
        const auto inertia = fixture::take(accepted->mass_action(
            accepted->identity(), chart, {id, extension}, work, work, workspace, memory));
        CHECK(inertia.identity.chart == id);
        CHECK(inertia.identity.context == accepted->identity().context);
        CHECK(exact(inertia.total_mass_kg) == Q{1, 10});
        REQUIRE(inertia.reduced_kg_metres.size() == extension.size());
        Q inertia_work = 0;
        for (std::size_t i = 0; i < extension.size(); ++i)
            inertia_work +=
                exact(extension[i][0]) * exact(inertia.reduced_kg_metres.values()[i][0]);
        // Exact integral of rho*x*x on the unit-span, constant-thickness rectangle.
        CHECK(inertia_work == Q{1, 30});
        const auto free_size = extension.size();
        const auto entries = free_size * (free_size + 1) / 2;
        const auto undersized_mass =
            accepted->reduced_mass(accepted->identity(), chart, static_cast<core::Index>(free_size),
                                   entries - 1, work, work, workspace, memory);
        REQUIRE_FALSE(undersized_mass);
        CHECK(undersized_mass.error().code == core::FailureCode::ResourceExceeded);

        namespace eig = numerics::eigen;
        const auto spectral_size = 3 * free_size;
        const std::vector<double> modal_coordinates(spectral_size, 1.);
        const std::vector<numerics::linear::UnitDimensions> modal_units(spectral_size,
                                                                        {1, 0, 0, 0, 0, 0, 0});
        const auto accuracy = [](std::uint64_t id_value) {
            return eig::MetricRequirement{1e-12, core::ObservationId{id_value},
                                          core::ScopeId{id_value + 100}};
        };
        const auto eig_order = static_cast<core::Index>(spectral_size);
        const eig::GeneralizedRequest modal_request{
            {{modal_coordinates, 1e8},
             .1,
             modal_units,
             {0, 0, -2, 0, 0, 0, 0},
             {2, 1, 0, 0, 0, 0, 0},
             accepted->identity().context},
            {accuracy(55), accuracy(56), accuracy(57), eig::NotRequested{}},
            {core::Precision::Binary64,
             numerics::linear::RetainedPrecision{core::NumericalGeneration{1001}},
             {},
             nullptr},
            {eig_order,
             eig_order,
             {2 * static_cast<std::uint64_t>(eig_order), 0, 0, 1},
             numerics::linear::EstimateAdmission{std::uint64_t{128} * 1024 * 1024}},
            {},
            false};
        const auto check_spectrum = [&](const auto& request) {
            return accepted->eigen_spectrum(accepted->identity(), chart,
                                            core::NumericalGeneration{1000}, entries, request, work,
                                            work, work, workspace, memory);
        };
        auto forbidden_request = modal_request;
        forbidden_request.require_physical_coverage = true;
        const auto unsupported_coverage = check_spectrum(forbidden_request);
        REQUIRE_FALSE(unsupported_coverage);
        CHECK(unsupported_coverage.error().code == core::FailureCode::EigenCoverageUnresolved);
        const auto spectrum_result = check_spectrum(modal_request);
        INFO((spectrum_result ? -1 : static_cast<int>(spectrum_result.error().code)));
        REQUIRE(spectrum_result);
        const auto& spectrum = *spectrum_result;
        const auto& reduced_mass = spectrum.original_mass();
        CHECK(std::cmp_equal(reduced_mass.scalar_order, free_size));
        CHECK(exact(reduced_mass.total_mass_kg) == Q{1, 10});
        REQUIRE(reduced_mass.upper_kg.size() == entries);
        std::vector<Q> matrix_action(free_size);
        std::size_t mass_entry = 0;
        for (std::size_t col = 0; col < free_size; ++col) {
            for (std::size_t row = 0; row <= col; ++row) {
                const auto value = exact(reduced_mass.upper_kg.values()[mass_entry++]);
                matrix_action[row] += value * exact(extension[col][0]);
                if (row < col)
                    matrix_action[col] += value * exact(extension[row][0]);
            }
        }
        Q assembled_work{};
        for (std::size_t row = 0; row < free_size; ++row) {
            CHECK(matrix_action[row] == exact(inertia.reduced_kg_metres.values()[row][0]));
            assembled_work += exact(extension[row][0]) * matrix_action[row];
        }
        CHECK(assembled_work == Q{1, 30});
        // A single direct action on unequal signed component probes checks the
        // Cartesian block structure used to assemble the stored matrix.
        const std::array<Q, 3> weights{Q{1}, Q{-3, 2}, Q{7, 5}};
        std::vector<pg::PgCartesianExactPosition> mixed_direction(free_size);
        for (std::size_t row = 0; row < free_size; ++row)
            for (std::size_t axis = 0; axis < weights.size(); ++axis)
                mixed_direction[row][axis] =
                    own(exact(extension[row][0]) * weights[axis], work, memory);
        const auto mixed_action = fixture::take(accepted->mass_action(
            accepted->identity(), chart, {id, mixed_direction}, work, work, workspace, memory));
        for (std::size_t row = 0; row < free_size; ++row)
            for (std::size_t axis = 0; axis < weights.size(); ++axis)
                CHECK(exact(mixed_action.reduced_kg_metres.values()[row][axis]) ==
                      matrix_action[row] * weights[axis]);

        const auto& packet = std::get<eig::GeneralizedSpectrum>(spectrum.packet());
        CHECK(packet.eigenvalues().size() == spectral_size);
        CHECK(packet.mass_context().cache.matrix == core::NumericalGeneration{1000});
        CHECK(packet.stiffness_context() == accepted->identity().context);
        CHECK(exact(spectrum.original_residual()) <= Q{1e-12});
        CHECK(exact(spectrum.original_mass_gram().normalization) <= Q{1e-12});
        CHECK(exact(spectrum.original_mass_gram().orthogonality) <= Q{1e-12});
        std::vector<pg::PgCartesianExactPosition> mode_values(free_size), modal_scales(free_size);
        for (std::size_t row = 0; row < spectral_size; ++row) {
            mode_values[row / 3][row % 3] = own(Q{packet.basis().values()[row]}, work, memory);
            modal_scales[row / 3][row % 3] = own(Q{1}, work, memory);
        }
        const auto modal_mass = own(Q{.1}, work, memory);
        const auto modal_lambda = own(Q{1e8}, work, memory);
        const auto first_eigenvalue = own(Q{packet.eigenvalues().front()}, work, memory);
        const auto first_residual = fixture::take(accepted->eigen_residual_upper(
            accepted->identity(), chart, {id, mode_values}, first_eigenvalue,
            {modal_scales, modal_mass, modal_lambda}, work, work, work, workspace, memory));
        CHECK(exact(first_residual) <= exact(spectrum.original_residual()));
        const auto point = fixture::take(
            CasePgFlatDisplacement::prepare(source, chart, core::ObservationId{1}, work, memory));
        const auto modal_point = [&](std::size_t column, const auto& identity) {
            return spectrum.recover_mode_displacement(identity, chart, point, column, work, work,
                                                      workspace, memory);
        };
        const auto outside = modal_point(spectral_size, accepted->identity());
        REQUIRE_FALSE(outside);
        CHECK(outside.error().code == core::FailureCode::InvalidInput);
        auto stale_mode = accepted->identity();
        stale_mode.context.trial = core::TrialId{999};
        const auto model_mismatch = modal_point(0, stale_mode);
        REQUIRE_FALSE(model_mismatch);
        CHECK(model_mismatch.error().code == core::FailureCode::StaleGeneration);

        // At nu=0, axial motion of this one-metre rectangle is a fixed-free rod
        // mode. For E=200 Pa and rho=5 kg/m^3, lambda_1=10*pi^2 s^-2.
        // The specified mass scale equals total mass times (1 m)^2; the
        // normalized amplitude at the Case's x=0.75 m is sqrt(2)*sin(3*pi/8).
        constexpr auto axial_lambda = 98.69604401089359;
        constexpr auto axial_amplitude = 1.3065629648763766;
        std::size_t associations = 0;
        const auto lambdas = packet.eigenvalues();
        for (std::size_t column = 0; column < lambdas.size(); ++column) {
            if (std::abs(lambdas[column] - axial_lambda) > axial_lambda * .008)
                continue;
            const auto sample = fixture::take(modal_point(column, accepted->identity()));
            const auto& components = sample.displacement_metres;
            const auto axial = Q(abs(exact(components[0].lower))).convert_to<double>();
            if (std::abs(axial - axial_amplitude) > axial_amplitude * .005)
                continue;
            ++associations;
            CHECK(sample.id == core::ObservationId{1});
            CHECK(components[0].lower == components[0].upper);
            CHECK(components[1].lower == components[1].upper);
            CHECK(components[2].lower == components[2].upper);
            CHECK(abs(exact(components[1].lower)) <= Q{1e-7});
            CHECK(abs(exact(components[2].lower)) <= Q{1e-7});
        }
        CHECK(associations == 1);

        std::vector<pg::PgCartesianExactPosition> scales(extension.size());
        for (auto& scale : scales) {
            for (std::size_t axis = 0; axis < scale.size(); ++axis)
                scale[axis] = own(Q{static_cast<unsigned>(axis) + 1}, work, memory);
        }
        const auto eigenvalue = own(Q{7}, work, memory);
        const auto mass_scale = own(Q{3, 5}, work, memory);
        const auto lambda_scale = own(Q{11}, work, memory);
        const CasePgFlatEigenResidualScales eigen_scales{scales, mass_scale, lambda_scale};
        const auto residual_upper = fixture::take(
            accepted->eigen_residual_upper(accepted->identity(), chart, {id, extension}, eigenvalue,
                                           eigen_scales, work, work, work, workspace, memory));

        // Independently evaluate in exact Boost rationals, without the product arithmetic.
        const auto& k = accepted->reduced().center();
        const auto k_radius = accepted->reduced().tangent_radii();
        std::vector<Q> centers(3 * extension.size()), radii(centers.size());
        for (std::size_t col = 0; col < centers.size(); ++col) {
            const auto v = exact(extension[col / 3][col % 3]);
            const auto first = k.column_offsets()[col], end = k.column_offsets()[col + 1];
            for (auto j = first; j < end; ++j) {
                const auto slot = static_cast<std::size_t>(j);
                const auto row = static_cast<std::size_t>(k.row_indices()[slot]);
                centers[row] += Q{k.values()[slot]} * v;
                radii[row] += Q{k_radius[slot]} * abs(v);
            }
        }
        Q expected_bound = 0, center_only = 0, scaled_mode_norm = 0;
        for (std::size_t row = 0; row < centers.size(); ++row) {
            const auto scale = exact(scales[row / 3][row % 3]);
            const Q mv = exact(inertia.reduced_kg_metres.values()[row / 3][row % 3]);
            const Q center = abs(centers[row] - 7 * mv);
            expected_bound = std::max(expected_bound, Q{(center + radii[row]) * scale});
            center_only = std::max(center_only, Q{center * scale});
            scaled_mode_norm =
                std::max(scaled_mode_norm, Q{abs(exact(extension[row / 3][row % 3])) / scale});
        }
        CHECK(expected_bound > center_only);
        CHECK(exact(residual_upper) == expected_bound / (Q{33, 5} * scaled_mode_norm));
        const std::vector<pg::PgCartesianExactPosition> zero_mode(extension.size());
        const auto zero_residual =
            accepted->eigen_residual_upper(accepted->identity(), chart, {id, zero_mode}, eigenvalue,
                                           eigen_scales, work, work, work, workspace, memory);
        REQUIRE_FALSE(zero_residual);
        CHECK(zero_residual.error().code == core::FailureCode::InvalidInput);

        std::vector<pg::PgCartesianExactPosition> another(extension.size());
        for (std::size_t j = 0; j < another.size(); ++j)
            another[j][1] = own(exact(extension[j][0]), work, memory);
        const auto normalization_scale = own(Q{1, 30}, work, memory);
        const std::array mode_pair{pg::PgSparseChartInput{id, extension},
                                   pg::PgSparseChartInput{id, another}};
        const auto gram_errors = [&] {
            return fixture::take(accepted->mass_gram_errors(accepted->identity(), chart, mode_pair,
                                                            normalization_scale, work, work, work,
                                                            workspace, memory));
        };
        // The same affine field on perpendicular Cartesian axes is mass orthogonal.
        const auto orthogonal = gram_errors();
        CHECK(orthogonal.normalization.sign() == 0);
        CHECK(orthogonal.orthogonality.sign() == 0);
        for (std::size_t j = 0; j < another.size(); ++j)
            another[j][0] = own(exact(extension[j][0]), work, memory);
        // The analytical normalized Gram is now [[1,1],[1,2]]. The error
        // infinity norm is the sum in the second row, not the largest entry.
        const auto mixed = gram_errors();
        CHECK(exact(mixed.normalization) == 1);
        CHECK(exact(mixed.orthogonality) == 2);
        const auto no_modes =
            accepted->mass_gram_errors(accepted->identity(), chart, {}, normalization_scale, work,
                                       work, work, workspace, memory);
        REQUIRE_FALSE(no_modes);
        CHECK(no_modes.error().code == core::FailureCode::InvalidInput);

        auto foreign_mass = accepted->identity();
        foreign_mass.context.cache.matrix = core::NumericalGeneration{999};
        const auto stale_mass = accepted->mass_action(foreign_mass, chart, {id, extension}, work,
                                                      work, workspace, memory);
        REQUIRE_FALSE(stale_mass);
        CHECK(stale_mass.error().code == core::FailureCode::StaleGeneration);
        const auto wrong_mass_shape =
            accepted->mass_action(accepted->identity(), chart, {id, std::span{extension}.first(1)},
                                  work, work, workspace, memory);
        REQUIRE_FALSE(wrong_mass_shape);
        CHECK(wrong_mass_shape.error().code == core::FailureCode::InvalidInput);
        auto cancelled_mass = work;
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source mass_stop;
        REQUIRE(mass_stop.request_stop());
        cancelled_mass.cancellation = mass_stop.get_token();
        const auto interrupted_mass = accepted->mass_action(
            accepted->identity(), chart, {id, extension}, work, cancelled_mass, workspace, memory);
        REQUIRE_FALSE(interrupted_mass);
        CHECK(interrupted_mass.error().code == core::FailureCode::Cancelled);

        const auto observations = accepted->observations();
        REQUIRE(observations.size() == 2);
        CHECK(observations[0].id == core::ObservationId{1});
        CHECK(observations[0].kind == CasePgFlatObservationKind::Displacement);
        CHECK(observations[1].id == core::ObservationId{2});
        CHECK(observations[1].kind == CasePgFlatObservationKind::Reaction);
        const std::array<std::size_t, 2> components{3, 6};
        for (std::size_t i = 0; i < observations.size(); ++i) {
            for (const auto& value : std::span{observations[i].values}.first(components[i])) {
                CHECK(value.lower.sign() == 0);
                CHECK(value.upper.sign() == 0);
            }
        }
        std::array<std::optional<CasePgFlatObservationReference>, 3> values;
        values[0].emplace(CasePgFlatObservationReference{
            own(Q{1, 16}, work, memory), own(Q{1, 16}, work, memory), own(Q{1, 8}, work, memory)});
        values[2].emplace(CasePgFlatObservationReference{
            {}, own(Q{1, 8}, work, memory), own(Q{1, 8}, work, memory)});
        const auto checked = fixture::take(accepted->compare_observation(
            accepted->identity(), core::ObservationId{1}, CasePgFlatObservationKind::Displacement,
            values, work, memory));
        const auto& compared_x = checked[0];
        if (!compared_x)
            FAIL("The selected x displacement must be compared");
        CHECK(exact(compared_x->error_upper) == Q{1, 8});
        CHECK(exact(compared_x->case_tolerance) == Q{1, 8});
        CHECK(compared_x->within_case_tolerance);
        CHECK(compared_x->within_fixed_tolerance);
        CHECK_FALSE(checked[1]);
        const auto& compared_z = checked[2];
        if (!compared_z)
            FAIL("The selected z displacement must be compared");
        CHECK_FALSE(compared_z->within_case_tolerance);
        CHECK(compared_z->within_fixed_tolerance);
        auto& reference_x = values[0];
        if (!reference_x)
            FAIL("The x displacement reference must be present");
        reference_x->fixed_tolerance = own(Q{1, 16}, work, memory);
        const auto fixed = fixture::take(accepted->compare_observation(
            accepted->identity(), core::ObservationId{1}, CasePgFlatObservationKind::Displacement,
            values, work, memory));
        const auto& with_fixed_tolerance = fixed[0];
        if (!with_fixed_tolerance)
            FAIL("The x displacement must be compared with the tighter allowance");
        CHECK(with_fixed_tolerance->within_case_tolerance);
        CHECK_FALSE(with_fixed_tolerance->within_fixed_tolerance);
        const auto assert_stale = [&](const CasePgFlatEquilibriumIdentity& other) {
            const auto rejected = accepted->compare_observation(
                other, core::ObservationId{1}, CasePgFlatObservationKind::Displacement, values,
                work, memory);
            REQUIRE_FALSE(rejected);
            CHECK(rejected.error().code == core::FailureCode::StaleGeneration);
        };
        const auto owned = accepted->identity();
        auto other = owned;
        other.source.source.digest.bytes[0] ^= std::byte{1};
        assert_stale(other);
        other = owned;
        other.chart.bytes[0] ^= std::byte{1};
        assert_stale(other);
        other = owned;
        other.context.cache.fingerprint.bytes[0] ^= std::byte{1};
        assert_stale(other);
        other = owned;
        other.context.cache.matrix = core::NumericalGeneration{999};
        assert_stale(other);
        other = owned;
        other.context.trial = core::TrialId{999};
        assert_stale(other);
        other = owned;
        other.context.time = 1.0;
        assert_stale(other);
        other = owned;
        other.context.residual_layout = core::ScopeId{999};
        assert_stale(other);
        std::array<std::optional<CasePgFlatObservationReference>, 6> wrench;
        wrench[3].emplace();
        const auto moment = fixture::take(accepted->compare_observation(
            accepted->identity(), core::ObservationId{2}, CasePgFlatObservationKind::Reaction,
            wrench, work, memory));
        const auto& compared_moment = moment[3];
        if (!compared_moment)
            FAIL("The selected reaction moment must be compared");
        CHECK(compared_moment->error_upper.sign() == 0);
        CHECK(compared_moment->within_case_tolerance);
        CHECK(compared_moment->within_fixed_tolerance);
        const auto wrong_shape = accepted->compare_observation(
            accepted->identity(), core::ObservationId{2}, CasePgFlatObservationKind::Reaction,
            values, work, memory);
        REQUIRE_FALSE(wrong_shape);
        CHECK(wrong_shape.error().code == core::FailureCode::InvalidInput);
        auto cancelled = work;
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source stop;
        stop.request_stop();
        cancelled.cancellation = stop.get_token();
        const auto stopped_comparison = accepted->compare_observation(
            accepted->identity(), core::ObservationId{2}, CasePgFlatObservationKind::Reaction,
            wrench, cancelled, memory);
        REQUIRE_FALSE(stopped_comparison);
        CHECK(stopped_comparison.error().code == core::FailureCode::Cancelled);
        CHECK_FALSE(accepted->original_stiffness().entries().empty());
        CHECK_FALSE(accepted->reduced().center().values().empty());
        return;
    }

    const auto result =
        CasePgFlatIterate::reference(source, chart, inputs, caps, workspace, memory);
    INFO((result ? -1 : static_cast<int>(result.error().code)));
    REQUIRE(result);
    CHECK(result->accepted_step().sign() == 0);
    const auto seed = result->placement();
    CHECK(seed.identity == id);
    REQUIRE(seed.values.size() == reference.size());
    CHECK(std::ranges::equal(seed.values, reference));
    if (check == FlatCaseTrialCheck::Loaded)
        verify_momentum_block(chart, inputs, caps, workspace, memory, 0, Q{1, 25});
    const auto& trial = result->trial();
    const Q expected_potential{-1, 25};
    CHECK(exact(trial.potential().lower) <= expected_potential);
    CHECK(exact(trial.potential().upper) >= expected_potential);
    const CasePgFlatEquilibriumLimits exhausted{
        caps, {work, work, 128}, {work, work, work, order, order * order}, 0};
    const auto unavailable = solve_case_pg_flat_equilibrium(source, chart, inputs, {}, linear,
                                                            exhausted, workspace, memory);
    INFO((unavailable ? -1 : static_cast<int>(unavailable.error().code)));
    REQUIRE(unavailable);
    const auto* stopped = std::get_if<CasePgFlatEquilibriumUnconverged>(&*unavailable);
    REQUIRE(stopped);
    CHECK(stopped->failure.code == core::FailureCode::ResourceExceeded);
    CHECK(stopped->stage == CasePgFlatEquilibriumStage::AssembleTangent);
    CHECK(stopped->last_trial == context.trial);
    CHECK_FALSE(stopped->convergence);
    CHECK(std::ranges::equal(stopped->last_accepted.placement().values, seed.values));
    const auto native = trial.residual();
    REQUIRE(native.chart == id);
    REQUIRE(native.values.size() == reference.size());
    for (std::size_t i = 0; i < reference.size(); ++i)
        for (unsigned axis = 0; axis < 3; ++axis) {
            CHECK(exact(native.values[i][axis].lower) ==
                  -exact(force.newtons.values()[i][axis].upper));
            CHECK(exact(native.values[i][axis].upper) ==
                  -exact(force.newtons.values()[i][axis].lower));
        }

    {
        // Affine extension with a denominator too wide to form exact Green
        // strain at the reduced value cap. The determinant and original
        // coordinate transpose still use the exact placement and basis.
        const Q stretch = Q{5, 4} + Q{1, (Z{1} << 1000) + 1};
        auto limited = work;
        limited.algebra.maximum_value_bits = 1536;
        std::vector<pg::PgCartesianExactPosition> stretched(reference.size());
        for (std::size_t i = 0; i < reference.size(); ++i)
            for (unsigned axis = 0; axis < 3; ++axis)
                stretched[i][axis] =
                    own(exact(reference[i][axis]) * (axis == 0 ? stretch : Q{1}), work, memory);
        const auto& patch = bound.patch();
        const auto patch_id = fixture::take(patch.info()).identity;
        const auto placed = fixture::take(
            pg::detail::PgFlatPlacement::prepare(patch, {patch_id, stretched}, work, memory));
        const auto gradient = fixture::take(placed.gradient(patch, 0, work, memory));
        const auto enclosed =
            fixture::take(elastic.volume_actions(bound, gradient, nullptr, limited, memory));
        REQUIRE(enclosed.force_projection_fractional_bits == 256);
        const Q green = (stretch * stretch - 1) / 2;
        const Q volume = exact(gradient.jacobian_cubic_metres) / 2;
        // StVK with E=200 and nu=0 gives E*green^2/2 and Pxx=E*stretch*green.
        const Q energy_reference = volume * 100 * green * green;
        const auto check_containment = [](const Q& lower, const Q& upper, const Q& oracle) {
            CHECK(lower <= oracle);
            CHECK(oracle <= upper);
            CHECK(lower < upper);
            CHECK((upper - lower) < Q{1, Z{1} << 220});
        };
        check_containment(exact(enclosed.energy_joules.lower), exact(enclosed.energy_joules.upper),
                          energy_reference);
        REQUIRE(enclosed.original_force.size() == reference.size());
        Q work_lower{}, work_upper{};
        for (std::size_t i = 0; i < reference.size(); ++i) {
            const auto& row = enclosed.original_force.values()[i][0];
            const Q probe = exact(reference[i][0]);
            work_lower += probe * exact(probe < 0 ? row.upper : row.lower);
            work_upper += probe * exact(probe < 0 ? row.lower : row.upper);
        }
        check_containment(work_lower, work_upper, volume * 200 * stretch * green);
    }

    // δx=x meets the fixed leading edge. At F=I, its 1 m virtual extension
    // yields E times the exact reference volume in second variation.
    std::vector<pg::PgCartesianExactPosition> direction(reference.size());
    for (std::size_t i = 0; i < direction.size(); ++i)
        direction[i][0] = own(exact(reference[i][0]), work, memory);
    REQUIRE(trial.residual().zero_check != nullptr);
    std::vector<pg::PgCartesianExactPosition> transverse(direction.size());
    for (std::size_t i = 0; i < direction.size(); ++i)
        transverse[i][2] = own(exact(reference[i][0]), work, memory);
    // For the symmetric placement, delta z = x is odd and the x traction
    // supplies no work. An in-plane shear has zero applied work but is even.
    pg::detail::PgFlatDirectionScratch directions{memory};
    const auto check_direction = [&](const auto& values) {
        return fixture::take(
            trial.certify_zero_virtual_work({id, values}, work, memory, true, directions));
    };
    const auto odd = check_direction(transverse);
    CHECK(odd.exact_zero);
    CHECK(odd.parity == pg::detail::PgFlatReflectionParity::Odd);
    const auto again = check_direction(transverse);
    CHECK(again.exact_zero);
    CHECK(again.work.allocated_owned_payload_bytes < odd.work.allocated_owned_payload_bytes);
    for (auto& entry : transverse)
        entry[1] = std::move(entry[2]);
    const auto even = check_direction(transverse);
    CHECK_FALSE(even.exact_zero);
    CHECK(even.parity == pg::detail::PgFlatReflectionParity::Even);
    CHECK_FALSE(fixture::take(trial.certify_zero_virtual_work({id, direction}, work, memory, false,
                                                              directions))
                    .exact_zero);

    const auto action = fixture::take(trial.apply({id, direction}, work, memory));
    Q virtual_work = 0;
    for (std::size_t i = 0; i < direction.size(); ++i)
        virtual_work += exact(direction[i][0]) * exact(action.values()[i][0]);
    CHECK(virtual_work == Q{4});

    if (check == FlatCaseTrialCheck::Native) {
        const auto* basis = fixture::take(bound.patch().conditioning().reference_basis());
        const auto geometry = fixture::take(basis->source());
        REQUIRE(fixture::take(geometry.partition.volumes()).size() == 8);
        using Assembly = pg::detail::PgFlatTangentAssembly;
        const auto original_order = 3 * reference.size();
        const auto maximum_entries = original_order * (original_order + 1) / 2;
        coupling::detail::CasePgFlatTangentScratch scratch{memory};
        const auto start = memory.allocated_bytes();
        const auto matrix = fixture::take(trial.assemble_native_tangent(
            maximum_entries, work, memory, Assembly::Exact, &scratch));
        const auto cold = memory.allocated_bytes() - start;
        core::ResourcePlan foreign{0};
        const auto mismatched = trial.assemble_native_tangent(maximum_entries, work, foreign,
                                                              Assembly::Exact, &scratch);
        REQUIRE_FALSE(mismatched);
        CHECK(mismatched.error().code == core::FailureCode::InvalidInput);
        CHECK(foreign.allocated_bytes() == 0);
        const auto repeat = memory.allocated_bytes();
        const auto replayed = fixture::take(trial.assemble_native_tangent(
            maximum_entries, work, memory, Assembly::Exact, &scratch));
        CHECK(memory.allocated_bytes() - repeat < cold);
        REQUIRE(matrix.entries().size() == replayed.entries().size());
        REQUIRE(matrix.entries().data() != replayed.entries().data());
        for (std::size_t k = 0; k < matrix.entries().size(); ++k) {
            const auto& a = matrix.entries()[k];
            const auto& b = replayed.entries()[k];
            CHECK(a.column == b.column);
            CHECK(a.row == b.row);
            CHECK(a.newtons_per_metre == b.newtons_per_metre);
        }
        REQUIRE_FALSE(matrix.entries().empty());
        CHECK(matrix.absolute_entry_radius()->sign() == 0);
        std::pair<core::Index, core::Index> previous{-1, -1};
        for (const auto& entry : matrix.entries()) {
            const std::pair key{entry.column, entry.row};
            REQUIRE(key > previous);
            CHECK(entry.row <= entry.column);
            previous = key;
        }
        const auto combined = fixture::take(matrix.apply({id, direction}, work, memory));
        for (std::size_t row = 0; row < combined.size(); ++row)
            for (unsigned axis = 0; axis < 3; ++axis)
                CHECK(exact(combined.values()[row][axis]) == exact(action.values()[row][axis]));
        const auto reduced_order = exact_chart.free_columns().size() * 3;
        const auto reduce_limits = pg::detail::PgFlatReductionLimits{
            work,
            work,
            work,
            reduced_order,
            reduced_order * reduced_order,
            pg::detail::PgFlatTangentRetention::OriginalEnclosure};
        const auto reduced = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
            exact_chart, trial.residual(), matrix, core::NumericalGeneration{77}, reduce_limits,
            workspace, memory));
        const auto centers = reduced.original_tangent();
        if (!centers)
            FAIL("The reduced physical centers must be retained");
        CHECK(centers->entry_radius.sign() == 0);
        REQUIRE(reduced.center().rows() == static_cast<core::Index>(reduced_order));
        Q quadratic = 0;
        std::size_t lower_slot = 0;
        const auto chart_columns = exact_chart.free_columns();
        const auto& values = reduced.center();
        const auto offsets = values.column_offsets();
        for (std::size_t column = 0; column < reduced_order; ++column)
            for (auto at = offsets[column]; at < offsets[column + 1]; ++at) {
                const auto ordinal = static_cast<std::size_t>(at);
                const auto row = static_cast<std::size_t>(values.row_indices()[ordinal]);
                if (row < column)
                    continue;
                REQUIRE(lower_slot < centers->lower_centers.size());
                const auto k = exact(centers->lower_centers[lower_slot++]);
                quadratic +=
                    (row == column ? 1 : 2) * k *
                    exact(direction[static_cast<std::size_t>(chart_columns[row / 3])][row % 3]) *
                    exact(
                        direction[static_cast<std::size_t>(chart_columns[column / 3])][column % 3]);
            }
        CHECK(quadratic == Q{4});

        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source stop;
        REQUIRE(stop.request_stop());
        auto cancelled = work;
        cancelled.cancellation = stop.get_token();
        core::ResourcePlan refused{0};
        const auto interrupted = trial.assemble_native_tangent(maximum_entries, cancelled, refused);
        REQUIRE_FALSE(interrupted);
        CHECK(interrupted.error().code == core::FailureCode::Cancelled);
        CHECK(refused.allocated_bytes() == 0);
        const auto no_space =
            trial.assemble_native_tangent(maximum_entries, work, refused, Assembly::Exact);
        REQUIRE_FALSE(no_space);
        CHECK(no_space.error().code == core::FailureCode::ResourceExceeded);
        CHECK(refused.allocated_bytes() == 0);
        return;
    }

    const auto inertia = fixture::take(trial.original_mass_action({id, direction}, work, memory));
    CHECK(inertia.chart == id);
    CHECK(exact(inertia.mass_kg) == Q{1, 10});
    Q inertial_work = 0;
    for (std::size_t i = 0; i < direction.size(); ++i)
        inertial_work += exact(direction[i][0]) * exact(inertia.original_kg_metres.values()[i][0]);
    // On the unit-span rectangle, the mean square of the affine extension is 1/3.
    CHECK(inertial_work == Q{1, 30});

    coupling::detail::CasePgFlatStepScratch step{memory};
    core::ResourcePlan foreign{0};
    const auto rejected = trial.directional_potential({id, direction}, work, foreign, &step.energy);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().code == core::FailureCode::InvalidInput);
    const auto first_energy = memory.allocated_bytes();
    const auto directional =
        fixture::take(trial.directional_potential({id, direction}, work, memory, &step.energy));
    const auto energy_bytes = memory.allocated_bytes() - first_energy;
    const auto next_energy = memory.allocated_bytes();
    const auto repeated =
        fixture::take(trial.directional_potential({id, direction}, work, memory, &step.energy));
    CHECK(memory.allocated_bytes() - next_energy < energy_bytes);
    for (std::size_t i = 0; i < directional.coefficients.size(); ++i) {
        CHECK(repeated.coefficients[i].lower == directional.coefficients[i].lower);
        CHECK(repeated.coefficients[i].upper == directional.coefficients[i].upper);
    }
    const auto& coefficients = directional.coefficients;
    CHECK(exact(coefficients[1].lower) <= Q{-1, 25});
    CHECK(exact(coefficients[1].upper) >= Q{-1, 25});
    CHECK(exact(coefficients[2].lower) == Q{2});
    CHECK(exact(coefficients[3].lower) == Q{2});
    CHECK(exact(coefficients[4].lower) == Q{1, 2});
    for (std::size_t power = 2; power < coefficients.size(); ++power)
        CHECK(coefficients[power].lower == coefficients[power].upper);

    auto line = fixture::take(
        prepare_case_pg_flat_line_search(source, coefficients, coefficients[1], work, memory));
    for (unsigned level = 0; level <= 6; ++level) {
        auto candidate = fixture::take(line.next(work, memory));
        const Q alpha{1, Z{1} << level};
        const Q lambda = 1 + alpha;
        const Q green = (lambda * lambda - 1) / 2;
        const Q expected = 2 * green * green - lambda / 25;
        CAPTURE(level);
        CHECK(exact(candidate.step) == alpha);
        CHECK(exact(candidate.potential.lower) <= expected);
        CHECK(exact(candidate.potential.upper) >= expected);
        CHECK(candidate.sufficient_decrease == (level == 6));
        if (candidate.sufficient_decrease) {
            // Use the same original direction; at the accepted line fraction
            // re-evaluate the actual Case, including its admissibility check.
            std::vector<pg::PgCartesianExactPosition> candidate_coordinates(reference.size());
            for (std::size_t i = 0; i < reference.size(); ++i)
                for (unsigned axis = 0; axis < 3; ++axis)
                    candidate_coordinates[i][axis] =
                        own(exact(reference[i][axis]) + alpha * exact(direction[i][axis]), work,
                            memory);
            const auto candidate_trial = [&](core::ResourcePlan& plan) {
                return CasePgFlatTrial::prepare_candidate(
                    chart, inputs, {id, candidate_coordinates}, caps, workspace, plan,
                    pg::detail::PgFlatForceGrid::Standard, &step);
            };
            // Even a subspan of the force scratch must stay read-only if
            // a caller mistakenly supplies it as the original placement.
            for (const bool raw : {true, false}) {
                pg::detail::PgFlatActionScratch scratch{memory};
                auto& buffer = raw ? scratch.raw_force : scratch.shape_dual;
                buffer = fixture::take(memory.allocate<pg::PgCartesianExactPosition>(
                    static_cast<core::Index>(candidate_coordinates.size() + 1),
                    core::Operation::EvaluateStructure));
                auto overlap = buffer.values().subspan(1);
                for (std::size_t j = 0; j < overlap.size(); ++j)
                    for (std::size_t axis = 0; axis < 3; ++axis)
                        overlap[j][axis] = own(exact(candidate_coordinates[j][axis]), work, memory);
                const auto before_alias = memory.allocated_bytes();
                const auto conflict =
                    CasePgFlatTrial::prepare(chart, inputs, {id, overlap}, caps, workspace, memory,
                                             pg::detail::PgFlatForceGrid::Standard, &scratch);
                REQUIRE_FALSE(conflict);
                CHECK(conflict.error().code == core::FailureCode::InvalidInput);
                REQUIRE(memory.allocated_bytes() == before_alias);
                for (std::size_t j = 0; j < overlap.size(); ++j)
                    for (std::size_t axis = 0; axis < 3; ++axis)
                        CHECK(overlap[j][axis] == candidate_coordinates[j][axis]);
            }
            const auto* gram_slots = step.energy.gram.values.values().data();
            const auto refused_candidate = candidate_trial(foreign);
            REQUIRE_FALSE(refused_candidate);
            CHECK(refused_candidate.error().code == core::FailureCode::InvalidInput);
            CHECK(step.energy.gram.values.values().data() == gram_slots);
            const auto before_candidate = memory.allocated_bytes();
            const auto shared = fixture::take(candidate_trial(memory));
            const auto shared_bytes = memory.allocated_bytes() - before_candidate;
            CHECK(step.action.green.values.size() == 0);
            CHECK(step.action.projected_green.values.size() == 0);
            CHECK(step.action.products.size() == 0);
            CHECK(step.action.gradient.size() == 0);
            CHECK(step.energy.gram.values.size() > 0);
            const auto fresh_start = memory.allocated_bytes();
            const auto fresh = fixture::take(CasePgFlatTrial::prepare(
                chart, inputs, {id, candidate_coordinates}, caps, workspace, memory));
            CHECK(shared_bytes < memory.allocated_bytes() - fresh_start);
            CHECK(shared.potential().lower == fresh.potential().lower);
            CHECK(shared.potential().upper == fresh.potential().upper);
            const auto after_candidate = fixture::take(
                trial.directional_potential({id, direction}, work, memory, &step.energy));
            for (std::size_t k = 0; k < coefficients.size(); ++k) {
                CHECK(after_candidate.coefficients[k].lower == coefficients[k].lower);
                CHECK(after_candidate.coefficients[k].upper == coefficients[k].upper);
            }
            const auto shared_rows = shared.residual().values;
            const auto fresh_rows = fresh.residual().values;
            REQUIRE(shared_rows.size() == fresh_rows.size());
            for (std::size_t j = 0; j < shared_rows.size(); ++j)
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    CHECK(shared_rows[j][axis].lower == fresh_rows[j][axis].lower);
                    CHECK(shared_rows[j][axis].upper == fresh_rows[j][axis].upper);
                }
            const auto evaluate = [&](core::ResourcePlan& plan) {
                return CasePgFlatTrial::prepare(
                    chart, inputs, {id, candidate_coordinates}, caps, workspace, plan,
                    pg::detail::PgFlatForceGrid::Standard, &step.action);
            };
            const auto invalid = evaluate(foreign);
            REQUIRE_FALSE(invalid);
            CHECK(invalid.error().code == core::FailureCode::InvalidInput);
            CHECK(foreign.allocated_bytes() == 0);
            const auto first = memory.allocated_bytes();
            const auto actual = fixture::take(evaluate(memory));
            const auto bytes = memory.allocated_bytes() - first;
            const auto next = memory.allocated_bytes();
            const auto replay = fixture::take(evaluate(memory));
            CHECK(memory.allocated_bytes() - next < bytes);
            CHECK(replay.potential().lower == actual.potential().lower);
            CHECK(replay.potential().upper == actual.potential().upper);
            const auto a = actual.residual().values;
            const auto b = replay.residual().values;
            REQUIRE(a.size() == b.size());
            REQUIRE(a.data() != b.data());
            for (std::size_t i = 0; i < a.size(); ++i)
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    CHECK(a[i][axis].lower == b[i][axis].lower);
                    CHECK(a[i][axis].upper == b[i][axis].upper);
                }
            CHECK(exact(actual.potential().lower) <= expected);
            CHECK(exact(actual.potential().upper) >= expected);
        }
    }

    for (std::size_t i = 0; i < direction.size(); ++i) {
        direction[i][0] = own(-exact(reference[i][0]), work, memory);
        direction[i][1] = own(exact(reference[i][1]), work, memory);
        direction[i][2] = own(exact(reference[i][2]), work, memory);
    }
    const auto inverted =
        CasePgFlatTrial::prepare(chart, inputs, {id, direction}, caps, workspace, memory);
    REQUIRE_FALSE(inverted);
    if (!inverted)
        CHECK(inverted.error().code == core::FailureCode::GeometryInvalid);
}

} // namespace

TEST_CASE("Flat Case trial connects admissibility, dead load and original tangent work",
          "[flat-loaded-trial][R-05][ST-08][N4-05][FD-10][J1-D01][negative]") {
    verify_flat_case_trial(FlatCaseTrialCheck::Loaded);
}

namespace {
enum class TransientCheck : std::uint8_t { Momentum, Effective, Structural, Direct };
void verify_transient_block(TransientCheck check) {
    using namespace coupling::detail;
    auto input = case_with_rules("coupled_transient");
    auto& model = input.field("model");
    auto& material = model.field("materials").elements.front();
    material.set("young", fixture::json("200"));
    material.set("density", fixture::json("5"));
    model.field("geometry")
        .elements.front()
        .field("thickness")
        .set("values", fixture::json("[0.02,0.02,0.02,0.02]"));
    input.field("analysis")
        .set("intervals", fixture::json(R"([{"start":0,"end":1,"step":0.5,"restart":"initial"}])"));
    core::ResourcePlan memory{fixture::budget};
    auto work = limits();
    work.maximum_scalar_operations = 700'000'000;
    work.maximum_partition_visits = 20'000'000;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto source = si(input, memory);
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    REQUIRE_FALSE(chart.static_source());
    REQUIRE(chart.motion() == nullptr);
    const auto shell = numerics::PatchId{1};
    const auto static_binding = chart.static_point_patch(shell, 1);
    REQUIRE_FALSE(static_binding);
    CHECK(static_binding.error().code == core::FailureCode::Unsupported);
    const auto rules = fixture::take(CasePgFlatQuadrature::prepare(source, work, memory));
    const auto prepared = fixture::take(CasePgFlatPreparedPatch::prepare_unloaded_transient(
        source, chart, shell, 1, rules, work, memory));
    const std::array inputs{prepared.trial_input()};
    const auto& patch = inputs.front();
    REQUIRE(patch.force.newtons.size() == patch.bound.patch().reference_coordinates().size());
    for (const auto& row : patch.force.newtons.values())
        for (const auto& item : row) {
            CHECK(item.lower.sign() == 0);
            CHECK(item.upper.sign() == 0);
        }
    const CasePgFlatTrialLimits caps{work, work, 32, 10};
    if (check == TransientCheck::Structural || check == TransientCheck::Direct) {
        namespace ls = numerics::linear;
        const auto& constraint = chart.chart();
        const auto id = fixture::take(constraint.identity());
        const auto free = constraint.free_columns();
        const auto reference = patch.bound.patch().reference_coordinates();
        const auto order = 3 * free.size();
        const auto native = 3 * reference.size();
        auto mass = work;
        mass.maximum_partition_visits = 500'000'000;
        mass.maximum_scalar_operations = 5'000'000'000ULL;
        const PgFlatStructuralLimits limits{
            {work, work, caps, work},
            {mass, work, native * (native + 1) / 2},
            {work, work, work, order, order * order,
             pg::detail::PgFlatTangentRetention::OriginalEnclosure}};
        std::vector<pg::PgCartesianExactPosition> q(free.size()), u(free.size()), past(free.size()),
            zero(free.size());
        for (std::size_t i = 0; i < free.size(); ++i) {
            const auto& point = reference[static_cast<std::size_t>(free[i])];
            for (std::size_t k = 0; k < 3; ++k) {
                q[i][k] = own(exact(point[k]), work, memory);
                past[i][k] = own(exact(point[0]) * Q{static_cast<int>(k) + 1, 128}, work, memory);
                u[i][k] = own(-exact(point[0]) / 64, work, memory);
            }
        }
        const auto now = own(1, work, memory), last = own(Q{1, 2}, work, memory),
                   start = own(0, work, memory);
        const PgFlatMotionSample current{now, {id, q}, {id, u}},
            previous{last, {id, q}, {id, past}}, older{start, {id, q}, {id, zero}};
        auto context = sparse_test::context();
        context.time = 1.;
        auto prepare = [&](const PgFlatMotionSample& endpoint) {
            return prepare_pg_flat_structural_step(chart, inputs, endpoint, previous, older,
                                                   core::NumericalGeneration{43}, limits, workspace,
                                                   memory);
        };
        auto foreign = current;
        foreign.velocity_metres_per_second.identity.bytes[0] ^= std::byte{1};
        const auto rejected = prepare(foreign);
        REQUIRE_FALSE(rejected);
        CHECK(rejected.error().code == core::FailureCode::StaleGeneration);
        auto assembled = prepare(current);
        INFO("reduction " << (assembled ? -1 : static_cast<int>(assembled.error().code)));
        const auto reduced = fixture::take(std::move(assembled));
        sparse_test::Fixture numerics_fixture{static_cast<core::Index>(order)};
        std::ranges::fill(numerics_fixture.unknown_units, ls::UnitDimensions{1, 0, 0, 0, 0, 0, 0});
        std::ranges::fill(numerics_fixture.residual_units,
                          ls::UnitDimensions{1, 1, -2, 0, 0, 0, 0});
        const ls::SparseOperator matrix{reduced.center(), context};
        const ls::Rhs<double> rhs{reduced.projected_rhs(), context, core::RhsGeneration{44}};
        const auto scales = numerics_fixture.scales(context);
        auto result = pg::detail::solve_pg_flat_correction(
            {matrix, reduced.tangent_radii(), rhs, reduced.original_rhs(), scales},
            numerics_fixture.precision(), sparse_test::accuracy(),
            sparse_test::limits(static_cast<core::Index>(order)), work, memory);
        INFO("solve " << (result ? -1 : static_cast<int>(result.error().code)));
        const auto corrected = fixture::take(std::move(result));
        pg::detail::ReferenceArithmetic math{work, memory};
        std::vector<pg::PgCartesianExactPosition> delta(free.size());
        bool moved = false;
        for (std::size_t i = 0; i < free.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                delta[i][k] = pg::detail::pg_flat_correction_entry(corrected.solution.values(),
                                                                   3 * i + k, math);
                moved |= delta[i][k].sign() != 0;
            }
        REQUIRE(moved);
        const auto correction = fixture::take(PgFlatBdf2Correction::solve(
            chart, current, previous, older, {id, delta}, work, memory));
        if (check == TransientCheck::Structural) {
            // Re-evaluate the inhomogeneous part in the original chart with u
            // and its back-substitution kept distinct. The full action below
            // additionally reintegrates all 216 nonzero-direction components.
            std::vector<pg::PgCartesianExactPosition> du(free.size());
            Q magnitude{};
            for (std::size_t i = 0; i < free.size(); ++i)
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto shift = exact(delta[i][k]);
                    const auto change = exact(correction.step().delta_velocity.values[i][k]);
                    CHECK(exact(u[i][k]) + change == 3 * shift);
                    du[i][k] = own(change - 3 * shift, work, memory);
                    magnitude += abs(shift);
                }
            const PgFlatBdf2Step affine{current, previous, older, {id, zero}, {id, du}};
            const auto base = fixture::take(
                evaluate_pg_flat_momentum(chart, inputs, affine, limits.motion, workspace, memory));
            std::vector<pg::PgCartesianExactPosition> native_rows(reference.size());
            for (std::size_t i = 0; i < reference.size(); ++i)
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto& row = base.original_newtons.values()[i][k];
                    REQUIRE(exact(row.lower) == exact(row.upper));
                    native_rows[i][k] = own(
                        exact(row.lower) + exact(base.original_delta.values()[i][k]), work, memory);
                }
            const auto dual =
                fixture::take(constraint.transpose({id, native_rows}, work, workspace, memory));
            std::vector<Q> rows(order);
            for (std::size_t i = 0; i < order; ++i)
                rows[i] = exact(dual.independent_force.values()[i / 3][i % 3]);
            const auto entries = reduced.original_tangent();
            if (!entries)
                FAIL("The physical dynamic tangent must be retained");
            std::size_t lower_slot = 0;
            const auto offsets = reduced.center().column_offsets();
            for (std::size_t col = 0; col < order; ++col)
                for (auto at = offsets[col]; at < offsets[col + 1]; ++at) {
                    const auto idx = static_cast<std::size_t>(at);
                    const auto row = static_cast<std::size_t>(reduced.center().row_indices()[idx]);
                    if (row < col)
                        continue;
                    REQUIRE(lower_slot < entries->lower_centers.size());
                    const auto coefficient = exact(entries->lower_centers[lower_slot++]);
                    rows[row] += coefficient * exact(delta[col / 3][col % 3]);
                    if (row != col)
                        rows[col] += coefficient * exact(delta[row / 3][row % 3]);
                }
            CHECK(lower_slot == entries->lower_centers.size());
            const Q radius = magnitude * exact(entries->entry_radius);
            const Q tolerance{1, 1'000'000'000'000LL};
            for (const auto& row : rows) {
                const Q upper = abs(row) + radius;
                CHECK(upper < tolerance);
            }
            return;
        }
        const auto response = fixture::take(evaluate_pg_flat_momentum(
            chart, inputs, correction.step(), limits.motion, workspace, memory));
        std::vector<pg::PgCartesianExactPosition> residual(reference.size());
        for (std::size_t i = 0; i < reference.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                const auto& row = response.original_newtons.values()[i][k];
                REQUIRE(exact(row.lower) == exact(row.upper));
                residual[i][k] = own(
                    exact(row.lower) + exact(response.original_delta.values()[i][k]), work, memory);
            }
        const auto recheck =
            fixture::take(constraint.transpose({id, residual}, work, workspace, memory));
        const Q tolerance{1, 1'000'000'000'000LL};
        for (std::size_t i = 0; i < free.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                CHECK(exact(response.kinematic.values()[i][k]) +
                          exact(response.delta_kinematic.values()[i][k]) ==
                      0);
                const Q remaining = abs(exact(recheck.independent_force.values()[i][k]));
                CHECK(remaining < tolerance);
            }
        return;
    }
    if (check == TransientCheck::Effective) {
        const auto id = fixture::take(chart.chart().identity());
        const auto reference = patch.bound.patch().reference_coordinates();
        const auto trial = fixture::take(
            CasePgFlatTrial::prepare(chart, inputs, {id, reference}, caps, workspace, memory));
        const auto order = 3 * reference.size();
        auto mass_budget = work;
        mass_budget.maximum_partition_visits = 500'000'000;
        mass_budget.maximum_scalar_operations = 5'000'000'000ULL;
        const PgFlatEffectiveLimits limits{mass_budget, work, order * (order + 1) / 2};
        const auto h = own(Q{1, 2}, work, memory);
        const auto zero = assemble_pg_flat_bdf2_tangent(trial, {}, limits, memory);
        REQUIRE_FALSE(zero);
        CHECK(zero.error().code == core::FailureCode::InvalidInput);
        const auto matrix = fixture::take(assemble_pg_flat_bdf2_tangent(trial, h, limits, memory));
        std::vector<pg::PgCartesianExactPosition> probe(reference.size());
        const std::array<Q, 3> amplitude{1, 2, -3};
        Q magnitude{};
        for (std::size_t i = 0; i < reference.size(); ++i)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const Q value = amplitude[axis] * exact(reference[i][0]);
                magnitude += abs(value);
                probe[i][axis] = own(value, work, memory);
            }
        const auto action = fixture::take(matrix.apply({id, probe}, work, memory));
        const auto elastic = fixture::take(trial.apply({id, probe}, work, memory));
        const auto inertial = fixture::take(trial.original_mass_action({id, probe}, work, memory));
        const Q radius = magnitude * exact(*matrix.absolute_entry_radius());
        std::array<Q, 3> energy{};
        Q norm{};
        for (std::size_t i = 0; i < reference.size(); ++i) {
            const auto x = exact(reference[i][0]);
            norm += abs(x);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto value = exact(action.values()[i][axis]);
                const Q direct = exact(elastic.values()[i][axis]) +
                                 9 * exact(inertial.original_kg_metres.values()[i][axis]);
                CHECK(abs(value - direct) <= radius);
                energy[axis] += x * value;
            }
        }
        const std::array<Q, 3> expected{Q{43, 10}, Q{46, 10}, Q{-69, 10}};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            CHECK(abs(energy[axis] - expected[axis]) <= norm * radius);
            CHECK(abs(energy[axis] - expected[axis]) + norm * radius < Q{1, 1'000'000'000});
        }
        return;
    }
    verify_momentum_block(chart, inputs, caps, workspace, memory, 1, 0);

    auto moving = input;
    moving.field("model")
        .field("supports")
        .elements.front()
        .field("motion")
        .set(
            "translation",
            fixture::json(
                R"({"kind":"polynomial","origin":0,"scale":1,"coefficients":[[0,0,0],[0,0,1]],"domain":[0,1]})"));
    const auto motion = try_placement_chart(si(moving, memory), work, workspace, memory, 1, {});
    REQUIRE_FALSE(motion);
    CHECK(motion.error().code == core::FailureCode::Unsupported);
    auto changed = input;
    changed.field("model").field("materials").elements.front().set("density", fixture::json("6"));
    const auto foreign = si(changed, memory);
    const auto mismatch = CasePgFlatPreparedPatch::prepare_unloaded_transient(
        foreign, chart, shell, 1, rules, work, memory);
    REQUIRE_FALSE(mismatch);
    CHECK(mismatch.error().code == core::FailureCode::StaleGeneration);
    const auto reject = [&](const fixture::JsonToken& candidate) {
        const auto altered = si(candidate, memory);
        const auto fixed = prepare_placement_chart(altered, work, workspace, memory);
        const auto quadrature = fixture::take(CasePgFlatQuadrature::prepare(altered, work, memory));
        const auto invalid = CasePgFlatPreparedPatch::prepare_unloaded_transient(
            altered, fixed, shell, 1, quadrature, work, memory);
        REQUIRE_FALSE(invalid);
        CHECK(invalid.error().code == core::FailureCode::Unsupported);
    };
    const auto loads = fixture::json(R"([{
       "kind":"traction","id":"1","region":{"target":{"kind":"shell","id":"1"},
       "kind":"edge","geometry":"1","boundary":1,"side":"interior"},
       "frame":"world","area":"reference","spatial":{"kind":"constant","value":[2,0,0]},
       "multiplier":{"kind":"constant","value":[1]}}])");
    auto loaded = input;
    loaded.field("analysis").set("loads", loads);
    reject(loaded);
    loaded = input;
    loaded.field("model").field("shells").elements.front().set("loads", loads);
    reject(loaded);
    auto damped = input;
    damped.field("model")
        .field("shells")
        .elements.front()
        .field("layers")
        .elements.front()
        .field("viscosity")
        .elements.front()
        .elements.front() = fixture::json("1");
    reject(damped);
}

} // namespace

TEST_CASE("Fixed transient Case keeps the structural inertia separate from aerodynamic loads",
          "[flat-transient-momentum][J1-D01][ST-08][FD-10][negative][verification]") {
    verify_transient_block(TransientCheck::Momentum);
}

TEST_CASE("The fixed structural correction closes the original linearized BDF2 rows",
          "[.flat-structural-step][J1-D01][ST-08][FD-10][negative][verification]") {
    verify_transient_block(TransientCheck::Structural);
}

TEST_CASE("The fixed structural correction survives direct integration of all original forces",
          "[.flat-structural-direct][J1-D01][ST-08][FD-10][negative][verification]") {
    verify_transient_block(TransientCheck::Direct);
}

TEST_CASE("The fixed-step dynamic tangent retains consistent inertia in all three axes",
          "[.flat-effective-tangent][J1-D01][ST-08][FD-10][negative][verification]") {
    verify_transient_block(TransientCheck::Effective);
}

TEST_CASE("Flat Case volumes assemble, merge and reduce the same exact native tangent",
          "[.flat-native-merge][R-05][ST-08][N4-05][negative][verification]") {
    verify_flat_case_trial(FlatCaseTrialCheck::Native);
}

TEST_CASE("Unloaded flat Case qualifies the physical reference equilibrium",
          "[.flat-equilibrium-reference][R-05][ST-08][N4-05][FD-10][verification]") {
    verify_flat_case_trial(FlatCaseTrialCheck::Unloaded);
}

TEST_CASE("Independent flat Case results cannot authorize one another's observations",
          "[.flat-equilibrium-owner][R-05][FD-09][negative][verification]") {
    verify_flat_case_trial(FlatCaseTrialCheck::ObservationOwners);
}

TEST_CASE("Flat output cadence selects only the requested observation IDs in order",
          "[flat-displacement][FD-11][IO4-05][verification][negative]") {
    const auto check = [](std::string_view ids, std::string_view every) {
        core::ResourcePlan memory{fixture::budget};
        const auto work = limits();
        auto document = flat_trial_document(FlatCaseTrialCheck::ObservationOwners);
        auto& request = document.field("output").field("observations");
        request.set("observations", fixture::json(ids));
        request.set("every_steps", fixture::json(every));
        const auto source = si(document, memory);
        const auto owner = fixture::take(source.source_case());
        const auto root = fixture::take(owner.get().root());
        pg::detail::ReferenceArithmetic math{work, memory};
        return coupling::detail::flat_observation_budget::selected_indices(root, math);
    };
    CHECK(check("[]", "1").size() == 0);
    const auto subset = check(R"(["2"])", "1");
    REQUIRE(subset.size() == 1);
    CHECK(subset.values().front() == 1);
    const auto both = check(R"(["2","1"])", "1");
    CHECK(std::ranges::equal(both.values(), std::array<std::size_t, 2>{1, 0}));
    bool rejected = false;
    try {
        static_cast<void>(check(R"(["1"])", "2"));
    } catch (const pg::detail::PartitionAbort& error) {
        rejected = error.failure.code == core::FailureCode::Unsupported;
    }
    CHECK(rejected);
}

TEST_CASE("Retained CSV words enclose both rational endpoints under the output allowance",
          "[flat-displacement][FD-09][IO4-05][verification][negative]") {
    using coupling::detail::flat_observation_budget::enclose;
    core::ResourcePlan memory{fixture::budget};
    const auto work = limits();
    pg::detail::ReferenceArithmetic math{work, memory};
    math.admit();
    const Q mid{1, 3};
    for (const auto& half_width : std::array<Q, 3>{Q{0}, Q{1, 10}, Q{1, 6}}) {
        const Q lower = mid - half_width, upper = mid + half_width;
        const pg::PgMaterialEnclosure interval{own(lower, work, memory), own(upper, work, memory)};
        const auto value = enclose(interval, own(Q{1}, work, memory), math);
        REQUIRE(value.exponent2 == 0);
        REQUIRE(value.low != 0);
        const Q center = Q{value.high} + Q{value.low};
        const Q radius{value.radius};
        CHECK(center - radius <= lower);
        CHECK(center + radius >= upper);
        const Q smaller{std::nextafter(value.radius, 0.0)};
        const bool insufficient = center - smaller > lower || center + smaller < upper;
        CHECK(insufficient);
        bool rejected = false;
        try {
            static_cast<void>(enclose(interval, own(smaller, work, memory), math));
        } catch (const pg::detail::PartitionAbort& error) {
            rejected = error.failure.code == core::FailureCode::PrecisionUnresolved;
        }
        CHECK(rejected);
    }
}

TEST_CASE("Typed flat Case observes exact physical world displacement in the accepted chart",
          "[flat-displacement][R-05][FD-09][ST-08][verification][negative]") {
    using coupling::detail::CasePgFlatDisplacement;
    auto input = placement_case();
    auto& observations = input.field("observations").elements;
    observations.front().set("quantity", fixture::string("displacement"));
    observations.front().field("point").set("coordinates", fixture::json("[0.75,0.25,0.5]"));
    const auto initial = observations.front();
    const auto add_observation = [&](std::string_view id, std::string_view coordinates,
                                     std::string_view side) {
        auto value = initial;
        value.set("id", fixture::string(id));
        value.field("point").set("coordinates", fixture::json(coordinates));
        value.field("point").set("side", fixture::string(side));
        observations.push_back(std::move(value));
    };
    add_observation("2", "[1.125,0.25,0.5]", "interior");
    add_observation("3", "[0.75,0.25,1]", "upper");
    add_observation("4", "[0.75,0.25,0.5]", "upper");
    add_observation("6", "[0.75,0.25,0.5]", "interior");
    observations.back().set("quantity", fixture::string("position"));
    add_observation("5", "[0.75,0.25,0.5]", "interior");
    observations.back().set("basis", fixture::json(R"({
        "kind":"explicit", "rotation":[[0,0,1],[1,0,0],[0,1,0]]
    })"));
    add_observation("7", "[0.75,0.25,0.5]", "interior");
    observations.back().set("basis", fixture::json(R"({
        "kind":"explicit", "rotation":[[1,0,0],[0,1,0],[0,0,1.01]]
    })"));

    core::ResourcePlan memory{fixture::budget};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    const auto source = si(input, memory);
    const auto chart = prepare_placement_chart(source, work, workspace, memory);
    const auto id = fixture::take(chart.chart().identity());
    const auto bound = fixture::take(chart.shell_reference(numerics::PatchId{1}, 1));
    const auto& patch = bound.patch();
    const auto reference = patch.reference_coordinates();
    const auto free = chart.chart().free_columns();
    const std::array<Q, 3> direction{Q{1, 8}, Q{-1, 16}, Q{1, 32}};
    std::vector<pg::PgCartesianExactPosition> r(free.size());
    // The skewed clamped edge is the plane Y−2−(Z−3)/8=0.
    // In this Case Y−2−(Z−3)/8 = 3s with the stated cyclic rotation.
    // Add the same affine shear in each world direction without moving the support.
    for (std::size_t j = 0; j < free.size(); ++j) {
        const auto column = static_cast<std::size_t>(free[j]);
        const auto& ref = reference[column];
        const Q offset =
            exact(ref[1]) - (13 * exact(patch.translation()[column]) + exact(ref[2])) / 8;
        for (std::size_t a = 0; a < 3; ++a)
            r[j][a] = own(exact(ref[a]) + direction[a] * offset, work, memory);
    }
    const auto q = fixture::take(chart.chart().lift({id, r}, work, workspace, memory));
    const auto prepare = [&](std::uint64_t observation) {
        return CasePgFlatDisplacement::prepare(source, chart, core::ObservationId{observation},
                                               work, memory);
    };
    const auto displacement = fixture::take(prepare(1));
    const auto top = fixture::take(prepare(3));
    const auto check_sample = [&](const auto& observation, std::uint64_t number) {
        const auto sample =
            fixture::take(observation.recover(chart, {id, q.values()}, work, memory));
        CHECK(sample.id == core::ObservationId{number});
        for (std::size_t a = 0; a < 3; ++a) {
            const Q expected = direction[a] * Q{9, 4};
            CHECK(exact(sample.displacement_metres[a].lower) == expected);
            CHECK(exact(sample.displacement_metres[a].upper) == expected);
        }
    };
    check_sample(displacement, 1);
    check_sample(top, 3);
    // Six live rationals per column and a fixed allowance for the point,
    // chart arithmetic and width guards. No spatial gradient is requested.
    auto shape_only = work;
    const auto integer_bytes = 4 * (work.algebra.maximum_work_bits / 8);
    const auto slots = 512 + 6 * reference.size();
    shape_only.algebra.external_memory =
        pg::ExactEstimateAdmission{(2 * slots + 1) * integer_bytes};
    for (const auto number : {1U, 3U}) {
        const auto bounded = fixture::take(CasePgFlatDisplacement::prepare(
            source, chart, core::ObservationId{number}, shape_only, memory));
        check_sample(bounded, number);
    }
    const auto seed = fixture::take(displacement.recover(chart, {id, reference}, work, memory));
    for (const auto& value : seed.displacement_metres) {
        CHECK(value.lower.sign() == 0);
        CHECK(value.upper.sign() == 0);
    }
    const auto reject = [](const auto& result, core::FailureCode reason) {
        REQUIRE_FALSE(result);
        if (!result)
            CHECK(result.error().code == reason);
    };
    reject(prepare(2), core::FailureCode::GeometryInvalid);
    reject(prepare(4), core::FailureCode::GeometryInvalid);
    const auto cyclic = fixture::take(prepare(5));
    const auto components = fixture::take(cyclic.recover(chart, {id, q.values()}, work, memory));
    for (std::size_t a = 0; a < 3; ++a) {
        const Q expected = direction[(a + 1) % 3] * Q{9, 4};
        CHECK(exact(components.displacement_metres[a].lower) == expected);
        CHECK(exact(components.displacement_metres[a].upper) == expected);
    }
    reject(prepare(7), core::FailureCode::GeometryInvalid);
    using coupling::detail::CasePgFlatPosition;
    reject(prepare(6), core::FailureCode::Unsupported);
    reject(CasePgFlatPosition::prepare(source, chart, core::ObservationId{1}, work, memory),
           core::FailureCode::Unsupported);
    const auto position = fixture::take(
        CasePgFlatPosition::prepare(source, chart, core::ObservationId{6}, work, memory));
    const auto point = fixture::take(position.recover(chart, {id, q.values()}, work, memory));
    // X=1+h*zeta/2, Y=2+3*s+t/4, Z=3+2*t in this rotated skew plate.
    const std::array<Q, 3> world{1 + Q{127, 200'000}, 2 + Q{9, 4} + Q{1, 16}, Q{7, 2}};
    for (std::size_t a = 0; a < 3; ++a) {
        const Q expected = world[a] + direction[a] * Q{9, 4};
        CHECK(exact(point[a].lower) == expected);
        CHECK(exact(point[a].upper) == expected);
    }
    reject(prepare(80), core::FailureCode::InvalidInput);

    auto wrong_chart_id = id;
    wrong_chart_id.bytes.back() ^= std::byte{1};
    reject(position.recover(chart, {wrong_chart_id, q.values()}, work, memory),
           core::FailureCode::StaleGeneration);
    reject(displacement.recover(chart, {wrong_chart_id, q.values()}, work, memory),
           core::FailureCode::StaleGeneration);
    reject(displacement.recover(chart, {id, q.values().first(1)}, work, memory),
           core::FailureCode::InvalidInput);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    auto cancelled = work;
    cancelled.cancellation = stop.get_token();
    reject(displacement.recover(chart, {id, q.values()}, cancelled, memory),
           core::FailureCode::Cancelled);
    auto foreign_input = input;
    foreign_input.field("observations")
        .elements.front()
        .field("point")
        .set("coordinates", fixture::json("[0.25,0.25,0.5]"));
    const auto foreign = si(foreign_input, memory);
    reject(CasePgFlatDisplacement::prepare(foreign, chart, core::ObservationId{1}, work, memory),
           core::FailureCode::StaleGeneration);
    const auto foreign_chart = prepare_placement_chart(foreign, work, workspace, memory);
    REQUIRE(fixture::take(foreign_chart.chart().identity()) == id);
    reject(displacement.recover(foreign_chart, {id, q.values()}, work, memory),
           core::FailureCode::StaleGeneration);
}

TEST_CASE("Flat Case convergence requires every physical bound and exact seed correction",
          "[flat-convergence][FD-09][FD-10][N4-05][R-05][negative]") {
    namespace c = coupling::detail;
    namespace ls = numerics::linear;
    auto input = case_with_rules();
    auto& numerical = input.field("numerics");
    numerical.field("linear").set("backend", fixture::string("sparse_llt"));
    auto& newton = numerical.field("newton");
    newton.set("absolute", fixture::json("0"));
    newton.set("relative", fixture::json("1"));
    newton.set("correction", fixture::json("1e-10"));
    auto& observations = input.field("observations").elements;
    auto& point = observations.front();
    point.set("quantity", fixture::string("displacement"));
    auto& point_budget = point.field("budget");
    for (auto& group : point_budget.field("groups").elements) {
        if (group.field("kind").wire() == R"("newton")")
            group.set("absolute", fixture::json("[1e-13,1e-13,1e-13]"));
    }
    // With a shared Newton/algebra representative, debit the allocation once.
    auto reaction = fixture::json(R"({
        "kind":"reaction","id":"2","support":"1","origin":[0,0,0],"basis":{"kind":"world"},
        "comparison":{"window":[0,0],"statistic":"instantaneous","side":"right",
                      "reference":{"kind":"none"}}
    })");
    auto reaction_budget = point_budget;
    for (const std::string field : {"absolute", "relative", "scale"}) {
        auto& values = reaction_budget.field(field).elements;
        const auto copy = values;
        values.insert(values.end(), copy.begin(), copy.end());
    }
    for (auto& group : reaction_budget.field("groups").elements) {
        if (group.field("kind").wire() == R"("newton")") {
            group = fixture::json(
                R"({"status":"covered_by","kind":"newton","representative":"algebra"})");
        } else if (group.field("status").wire() == R"("required")") {
            for (const std::string field : {"absolute", "relative"}) {
                auto& values = group.field(field).elements;
                const auto copy = values;
                values.insert(values.end(), copy.begin(), copy.end());
            }
            if (group.field("kind").wire() == R"("algebra")")
                group.set("covers", fixture::json(R"(["algebra","newton"])"));
        }
    }
    reaction.set("budget", std::move(reaction_budget));
    observations.push_back(std::move(reaction));

    core::ResourcePlan memory{fixture::budget};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    const auto source = si(input, memory);
    const auto chart_owner = prepare_placement_chart(source, work, workspace, memory);
    const auto& chart = chart_owner.chart();
    const auto policy =
        fixture::take(c::prepare_case_pg_flat_newton_policy(source, chart_owner, work, memory));
    const auto convergence =
        fixture::take(c::CasePgFlatConvergence::prepare(source, policy, work, memory));
    const auto limits = convergence.observation_limits();
    REQUIRE(limits.size() == 2);
    CHECK(limits[0].kind == c::CasePgFlatObservationKind::Displacement);
    CHECK(limits[1].kind == c::CasePgFlatObservationKind::Reaction);
    // 5% of (10^-12 m + 10^-12·1 m) less distinct algebra (2·10^-14 m).
    CHECK(exact(limits[0].tolerance[0]) == Q{8, 100'000'000'000'000LL});
    // The shared allocation is smaller than the 5% cap and must be preserved.
    CHECK(exact(limits[1].tolerance[5]) == Q{2, 100'000'000'000'000LL});

    const auto chart_id = fixture::take(chart.identity());
    const auto free = chart.free_columns();
    REQUIRE_FALSE(chart.pivots().empty());
    std::vector<pg::PgCartesianExactPosition> zero_free(free.size());
    const auto placement =
        fixture::take(chart.lift({chart_id, zero_free}, work, workspace, memory));
    const auto pivot = static_cast<std::size_t>(chart.pivots().front().dependent_column);
    const auto first_free = static_cast<std::size_t>(free.front());
    const auto n = free.size() * 3;
    const NativeRankOneTangent tangent{pivot, first_free, chart_id};
    auto reduce = [&](const Q& free_force, core::NumericalGeneration generation) {
        std::vector<pg::PgShellCartesianEnclosure> original(placement.size());
        original[first_free][0] = {own(free_force, work, memory), own(free_force, work, memory)};
        const pg::detail::PgFlatReductionLimits budget{work, work, work, n, n * n};
        return fixture::take(pg::detail::PgFlatReducedSystem::prepare(
            chart, {chart_id, original}, tangent, generation, budget, workspace, memory));
    };
    const auto zero = reduce(0, core::NumericalGeneration{40});
    const Q small_force{1, 50'000'000'000LL};
    const auto small = reduce(small_force, core::NumericalGeneration{41});
    const Q large_force{1, 1'000'000'000};
    const auto large = reduce(large_force, core::NumericalGeneration{42});
    auto context = sparse_test::context();
    context.time = 0;
    const sparse_test::Evaluator no_physical_linear_checks;
    auto solve = [&](const auto& reduced) {
        const ls::SparseOperator matrix{reduced.center(), context};
        const ls::Rhs<double> rhs{reduced.projected_rhs(), context, core::RhsGeneration{41}};
        const auto scales = fixture::take(policy.scales(chart_id, context));
        const ls::Precision<double> precision{
            ls::RetainedPrecision{core::NumericalGeneration{64}}, {}, no_physical_linear_checks};
        return fixture::take(pg::detail::solve_pg_flat_correction(
            {matrix, reduced.tangent_radii(), rhs, reduced.original_rhs(), scales}, precision,
            policy.linear_accuracy(core::ObservationId{31}, core::ObservationId{32}),
            policy.linear_limits(), work, memory));
    };
    const auto zero_correction = solve(zero);
    const auto small_correction = solve(small);
    const auto large_correction = solve(large);
    std::array<pg::PgMaterialEnclosure, 3> now_displacement{}, before_displacement{};
    std::array<pg::PgMaterialEnclosure, 6> now_wrench{}, before_wrench{};
    const std::array<c::CasePgFlatConvergenceObservation, 2> now{
        {{core::ObservationId{1}, now_displacement}, {core::ObservationId{2}, now_wrench}}};
    const std::array<c::CasePgFlatConvergenceObservation, 2> before{
        {{core::ObservationId{1}, before_displacement}, {core::ObservationId{2}, before_wrench}}};
    const c::CasePgFlatConvergenceSamples current{policy.source(), chart_id, context.trial, now};
    const c::CasePgFlatConvergenceSamples previous{policy.source(), chart_id, core::TrialId{9},
                                                   before};
    const auto relative_reference = own(Q{1}, work, memory);
    const pg::ExactRational no_relative_reference;
    auto evaluate = [&](const auto& reduced, const auto& correction,
                        const c::CasePgFlatConvergenceSamples* parent,
                        const pg::ExactRational& force_reference,
                        pg::PgSparseChartInput positions) {
        return convergence.evaluate(policy, chart, positions, reduced, force_reference, correction,
                                    current, parent, work, work, workspace, memory);
    };
    const pg::PgSparseChartInput accepted{chart_id, placement.values()};
    const auto seed =
        fixture::take(evaluate(zero, zero_correction, nullptr, relative_reference, accepted));
    CHECK(seed.converged());
    CHECK(seed.exact_zero_correction);
    const auto small_seed =
        fixture::take(evaluate(small, small_correction, nullptr, relative_reference, accepted));
    CHECK(small_seed.force);
    CHECK(small_seed.correction);
    CHECK_FALSE(small_seed.observations);
    CHECK_FALSE(small_seed.exact_zero_correction);
    CHECK_FALSE(small_seed.converged());
    const auto absolute_only = fixture::take(
        evaluate(small, small_correction, &previous, no_relative_reference, accepted));
    CHECK_FALSE(absolute_only.force);
    CHECK(absolute_only.correction);
    CHECK(absolute_only.constraints);
    CHECK(exact(absolute_only.scaled_force_upper) == small_force);

    const auto n4_cap =
        fixture::take(evaluate(large, large_correction, &previous, relative_reference, accepted));
    CHECK_FALSE(n4_cap.force);
    CHECK_FALSE(n4_cap.correction);
    CHECK(n4_cap.observations);
    CHECK(exact(n4_cap.scaled_force_upper) == large_force);

    // Equal centers can hide a change wider than the total budget.
    const Q half_width{11, 1'000'000'000'000'000LL};
    now_wrench[5] = {own(-half_width, work, memory), own(half_width, work, memory)};
    before_wrench[5] = {own(-half_width, work, memory), own(half_width, work, memory)};
    const auto wide =
        fixture::take(evaluate(zero, zero_correction, &previous, relative_reference, accepted));
    CHECK_FALSE(wide.observations);
    CHECK(wide.first_failed_observation == core::ObservationId{2});
    now_wrench[5] = {};
    before_wrench[5] = {};
    // A forbidden original constraint displacement is independent of all other checks.
    std::vector<pg::PgCartesianExactPosition> bad_positions(placement.size());
    for (std::size_t row = 0; row < bad_positions.size(); ++row)
        for (unsigned axis = 0; axis < 3; ++axis)
            bad_positions[row][axis] = own(exact(placement.values()[row][axis]), work, memory);
    bad_positions[pivot][0] =
        own(exact(bad_positions[pivot][0]) + Q{1, 100'000'000'000'000LL}, work, memory);
    const auto unsupported = fixture::take(
        evaluate(zero, zero_correction, &previous, relative_reference, {chart_id, bad_positions}));
    CHECK_FALSE(unsupported.constraints);
    CHECK_FALSE(unsupported.converged());
    const auto stale = evaluate(small, zero_correction, &previous, relative_reference, accepted);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    const auto replay = evaluate(zero, zero_correction, &current, relative_reference, accepted);
    REQUIRE_FALSE(replay);
    CHECK(replay.error().code == core::FailureCode::StaleGeneration);
}

#ifdef UVLAS_FLAT_RHS_CHECKPOINT
TEST_CASE("The replay profile rebuilds the physical primary-rule system before correction",
          "[.flat-replay-profile][FD-08][FD-10][IO4-06][negative][verification]") {
    auto input = flat_trial_document(FlatCaseTrialCheck::Loaded);
    input.field("resources")
        .set("maximum_memory_bytes", fixture::json(std::to_string(fixture::budget)));
    core::ResourcePlan memory{fixture::budget};
    const auto source = si(input, memory);
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    coupling::detail::CasePgFlatReplay replay;
    constexpr core::NumericalGeneration generation{11};
    const auto start = memory.allocated_bytes();
    const auto cancelled = app::prepare_flat_replay(replay, source, generation, workspace, memory,
                                                    partition_test::requested_stop_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);
    CHECK(memory.allocated_bytes() == start);
    core::ResourcePlan excessive{fixture::budget + 1};
    const auto denied =
        app::prepare_flat_replay(replay, source, generation, workspace, excessive, {});
    REQUIRE_FALSE(denied);
    CHECK(denied.error().code == core::FailureCode::ResourceExceeded);
    CHECK(excessive.allocated_bytes() == 0);
    const auto state = app::prepare_flat_replay(replay, source, generation, workspace, memory, {});
    INFO("bytes " << memory.allocated_bytes());
    if (!state)
        FAIL("replay failure " << static_cast<int>(state.error().code));
    // Work at the reference end = -(2 Pa)(0.02 m²)(1 m).
    CHECK(exact(state->seed.trial().potential().lower) <= Q{-1, 25});
    CHECK(exact(state->seed.trial().potential().upper) >= Q{-1, 25});
    CHECK(state->system().projected_rhs().generation() == generation);
    CHECK(state->system().original_rhs().size() == 216);
}

TEST_CASE("Application recovery budgets use SI time and a conservative tick limit",
          "[.flat-recovery-wall-budget][FD-11][IO4-06][negative][verification]") {
    auto input = case_with_rules();
    input.field("units").set("time", fixture::string("ms"));
    input.field("resources").set("maximum_wall_seconds", fixture::json("1.0000009"));
    core::ResourcePlan memory{fixture::budget};
    const auto source = si(input, memory);
    const auto work = limits();
    const auto case_cap = fixture::take(app::case_wall_nanoseconds(source, work, {}, memory));
    CHECK(case_cap == 1'000'000);
    const auto host_cap = fixture::take(app::case_wall_nanoseconds(source, work, 100, memory));
    CHECK(host_cap == 100);
    input.field("resources").set("maximum_wall_seconds", fixture::json("0.0000005"));
    const auto short_case = si(input, memory);
    const auto short_cap = fixture::take(app::case_wall_nanoseconds(short_case, work, {}, memory));
    CHECK(short_cap == 0);
    auto stopped = work;
    stopped.cancellation = partition_test::requested_stop_token();
    const auto cancelled = app::case_wall_nanoseconds(source, stopped, {}, memory);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);
}

namespace {

core::Result<io::SiRequest> recovery_si_request(const app::ValidatedCase&,
                                                const io::SiCatalog& catalog,
                                                const io::SiLimits& caps,
                                                core::ResourcePlan& memory,
                                                io::SiDiagnostic* diagnostic) noexcept {
    return fixture_si_request(catalog, caps, memory, diagnostic);
}

nlohmann::json initial_flat_request(const std::filesystem::path& path) {
    const auto checked = app::validate_case_file(path);
    REQUIRE(checked);
    const auto inventory = fixture::take(app::si_catalog_preview(*checked));
    auto request = nlohmann::json::parse(inventory.values());
    request["schema"] = "uvlas.si-requirements/1";
    for (auto& row : request.at("quantities")) {
        row["si_scale"] = "1";
        row["absolute"] = "1e-25";
        row["relative"] = "1e-25";
    }
    return request;
}

TEST_CASE(
    "Prepared static input keeps one reference but gives each run its own budget and output",
    "[.flat-reuse-reference][FD-08][FD-11][IO4-01][integration][IO4-05][negative][verification]") {
    namespace files = test::reference_file_fixture;
    namespace fs = std::filesystem;
    using Code = core::FailureCode;
    const files::Tree first;
    const files::Tree second;
    auto input = flat_trial_document(FlatCaseTrialCheck::Unloaded);
    input.field("observations").elements.pop_back();
    input.field("resources")
        .set("maximum_memory_bytes", fixture::json(std::to_string(fixture::budget)));
    input.field("resources").set("maximum_wall_seconds", fixture::json("7200"));
    input.field("resources").set("maximum_total_iterations", fixture::json("1"));
    const auto path = first.root / "case.json";
    const auto request = first.root / "requirements.json";
    const auto other = second.root / "case.json";
    const auto other_request = second.root / "requirements.json";
    const auto wire = input.wire();
    files::write_file(path, wire);
    auto doc = initial_flat_request(path);
    files::write_file(request, doc.dump());
    const std::stop_source preparation;
    auto retained = app::prepare_static_case(path, request, preparation.get_token());
    if (!retained)
        FAIL(retained.error().stage << " " << static_cast<int>(retained.error().failure.code));
    REQUIRE(preparation.request_stop());
    CHECK_FALSE(fs::exists(first.root / "results"));

    const auto refuse = [&](std::string_view stage) {
        auto result = app::run_prepared_case(*retained, other, other_request, {});
        REQUIRE_FALSE(result);
        CHECK(result.error().failure.code == Code::StaleGeneration);
        CHECK(result.error().stage == stage);
        CHECK_FALSE(fs::exists(second.root / "results"));
    };
    files::write_file(other, wire + " ");
    files::write_file(other_request, initial_flat_request(other).dump());
    refuse("prepared inputs");
    files::write_file(other, wire);
    auto changed = doc;
    changed.at("quantities").at(0)["absolute"] = "1.0000000000000000001e-25";
    files::write_file(other_request, changed.dump());
    refuse("prepared inputs");
    auto& rows = doc.at("quantities");
    std::reverse(rows.begin(), rows.end());
    for (auto& row : rows)
        row["si_scale"] = {{"numerator", "5"}, {"denominator", "5"}};
    files::write_file(other_request, doc.dump());
    const auto cancelled = app::run_prepared_case(*retained, other, other_request, {},
                                                  partition_test::requested_stop_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().failure.code == Code::Cancelled);
    CHECK_FALSE(fs::exists(second.root / "results"));

    for (const auto& cap :
         {app::StaticCaseRecoveryHostLimits{1, {}}, app::StaticCaseRecoveryHostLimits{{}, 0}}) {
        const auto refused = app::run_prepared_case(*retained, other, other_request, cap);
        REQUIRE_FALSE(refused);
        CHECK(refused.error().failure.code == Code::ResourceExceeded);
        CHECK_FALSE(fs::exists(second.root / "results"));
    }
    const int saved = std::fegetround();
    REQUIRE(saved == FE_TONEAREST);
    REQUIRE(std::fesetround(FE_DOWNWARD) == 0);
    const auto mismatch = app::run_prepared_case(*retained, other, other_request, {});
    REQUIRE(std::fesetround(saved) == 0);
    REQUIRE_FALSE(mismatch);
    CHECK(mismatch.error().failure.code == Code::PrecisionUnresolved);
    CHECK(mismatch.error().stage == "floating point environment");
    CHECK_FALSE(fs::exists(second.root / "results"));

    const auto before = app::run_prepared_case(*retained, path, request, {});
    if (!before)
        FAIL(before.error().stage << " " << static_cast<int>(before.error().failure.code));
    const auto after = app::run_prepared_case(*retained, other, other_request, {});
    if (!after)
        FAIL(after.error().stage << " " << static_cast<int>(after.error().failure.code));
    retained->reset();
    const auto read = [](const fs::path& root, const char* name) {
        std::ifstream file(root / "results" / name, std::ios::binary);
        REQUIRE(file.good());
        return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    };
    CHECK(read(first.root, "status.json") == before->result.status());
    CHECK(read(second.root, "status.json") == after->result.status());
    // The exact SI scale spelling belongs to the ledger. An equivalent input
    // must give the same physics but its own provenance and matching status.
    const auto inspect = [](const io::detail::ResolvedResultDocuments& result) {
        auto status = nlohmann::json::parse(result.result.status());
        const auto origin = nlohmann::json::parse(result.result.provenance());
        const auto matches = [](const nlohmann::json& node, std::string_view bytes) {
            const auto advertised = io::detail::decode_source_digest(node.get<std::string>());
            return advertised && *advertised == io::detail::source_digest(files::bytes_of(bytes));
        };
        CHECK(matches(status.at("provenance_sha256"), result.result.provenance()));
        CHECK(matches(origin.at("resolved_case_sha256"), result.resolved_case.text()));
        CHECK(status.at("completed") == true);
        CHECK(status.at("exit_code") == 0);
        status.erase("provenance_sha256");
        return status;
    };
    const auto initial_status = inspect(*before);
    const auto relocated_status = inspect(*after);
    CHECK(initial_status == relocated_status);
    auto ledger = nlohmann::json::parse(before->resolved_case.text());
    REQUIRE(ledger.at("quantities").size() == rows.size());
    for (auto& row : ledger.at("quantities")) {
        auto& scale = row.at("requirements").at("si_scale");
        REQUIRE(scale == "1");
        scale = {{"numerator", "5"}, {"denominator", "5"}};
    }
    const bool same_ledger = ledger == nlohmann::json::parse(after->resolved_case.text());
    CHECK(same_ledger);
    CHECK(read(first.root, "provenance.json") == before->result.provenance());
    CHECK(read(second.root, "provenance.json") == after->result.provenance());
    CHECK(read(first.root, "resolved-case.json") == before->resolved_case.text());
    CHECK(read(second.root, "resolved-case.json") == after->resolved_case.text());
    const auto csv = read(first.root, "observations.csv");
    CHECK(read(second.root, "observations.csv") == csv);
    CHECK(std::ranges::count(csv, '\n') == 4);
    for (int axis = 0; axis < 3; ++axis) {
        CHECK(
            csv.contains("0,0,0,0,1," + std::to_string(axis) +
                         ",displacement,m,world,/observations/0/point,,none,two_word,0,0,0,0\r\n"));
    }
}

TEST_CASE("Initial flat saves reject missing budget or invalid requirements before assembly",
          "[.flat-recovery-wall-budget][FD-11][IO4-06][negative][verification]") {
    namespace files = test::reference_file_fixture;
    namespace fs = std::filesystem;
    using Code = core::FailureCode;
    const files::Tree tree;
    const auto path = tree.root / "case.json";
    const auto requirements = tree.root / "requirements.json";
    const auto checkpoint = tree.root / "checkpoint-9";
    auto input = flat_trial_document(FlatCaseTrialCheck::Unloaded);
    input.field("resources")
        .set("maximum_memory_bytes", fixture::json(std::to_string(fixture::budget)));
    input.field("resources").set("maximum_wall_seconds", fixture::json("7200"));
    for (const auto field : {"maximum_total_iterations", "checkpoint_temporary_bytes"}) {
        auto denied = input;
        denied.field("resources")
            .set(field,
                 fixture::json(std::string_view{field} == "maximum_total_iterations" ? "0" : "31"));
        files::write_file(path, denied.wire());
        auto request = initial_flat_request(path);
        files::write_file(requirements, request.dump());
        const auto refusal = app::save_initial_flat_case(checkpoint, path, requirements);
        REQUIRE_FALSE(refusal);
        CHECK(refusal.error().failure.code == Code::ResourceExceeded);
        CHECK(refusal.error().failure.operation == core::Operation::SaveCheckpoint);
        const auto usage = std::string_view{field} == "maximum_total_iterations"
                               ? core::ResourceUsage{core::ResourceKind::Iterations, 1, 0}
                               : core::ResourceUsage{core::ResourceKind::Bytes, 32, 31};
        CHECK(refusal.error().failure.details.resources == usage);
        CHECK_FALSE(fs::exists(checkpoint));
        request["source_sha256"] = std::string(64, '0');
        files::write_file(requirements, request.dump());
        const auto changed = app::save_initial_flat_case(checkpoint, path, requirements);
        REQUIRE_FALSE(changed);
        CHECK(changed.error().failure.code == Code::InvalidInput);
        CHECK(changed.error().stage == "SI requirements");
        CHECK_FALSE(fs::exists(checkpoint));
        CHECK(std::distance(fs::directory_iterator(tree.root), fs::directory_iterator{}) == 2);
    }
}

// Each process starts in its own directory under the Python driver's temporary tree.
// Keep the producer and consumer in the same executable for runtime authentication.
TEST_CASE("The static application saves an in-flight first correction for a fresh process",
          "[.flat-app-save][FD-11][IO4-06][V-STATE][verification]") {
    const auto saved = app::save_initial_flat_case("checkpoint-7", "case.json", "requests.json");
    if (!saved) {
        INFO(app::case_diagnostic(saved.error()));
        FAIL(static_cast<int>(saved.error().failure.code));
    }
    CHECK_FALSE(std::filesystem::exists("results"));
}

TEST_CASE("The static application resumes after the saving process exits",
          "[.flat-app-resume][FD-11][IO4-06][V-STATE][verification]") {
    const auto result = app::resume_case("checkpoint-7", "case.json", "requests.json");
    if (!result) {
        INFO(app::case_diagnostic(result.error()));
        FAIL(static_cast<int>(result.error().failure.code));
    }
    REQUIRE(std::filesystem::exists("results/status.json"));
}

TEST_CASE("Standalone recovery consumes the authenticated first system in the equilibrium loop",
          "[.flat-resume-equilibrium][FD-08][IO4-06][R-05][negative][verification]") {
    namespace files = test::reference_file_fixture;
    namespace cp = io::detail;
    namespace flat = coupling::detail;
    const files::Tree tree;
    auto input = flat_trial_document(FlatCaseTrialCheck::Unloaded);
    input.field("observations").elements.pop_back();
    input.field("resources")
        .set("maximum_memory_bytes", fixture::json(std::to_string(fixture::budget)));
    input.field("resources").set("maximum_wall_seconds", fixture::json("7200"));
    input.field("resources").set("maximum_total_iterations", fixture::json("1"));
    const auto path = tree.root / "case.json";
    files::write_file(path, input.wire());
    const auto acquire = [&] {
        auto checked = app::validate_case_file(path);
        REQUIRE(checked);
        auto memory = std::make_unique<core::ResourcePlan>(fixture::budget);
        auto source = fixture::take(app::prepare_static_case_recovery_input(
            *checked, recovery_si_request, fixture_si_limits(), limits(), {}, *memory));
        return app::StaticCaseRecoveryLaunch{std::move(*checked), std::move(source),
                                             std::move(memory)};
    };
    const cp::CheckpointManifestLimits manifest{
        {8192, 8, 256, 128, 64, 32, 4096, {io::ParserAllocationMode::EstimateAdmission, 4'000'000}},
        {4, 2'000'000},
        8,
        2'000'000};
    const app::CaseCheckpointEnvelopeLimits caps{
        {11, 2'000'000}, manifest, {{256, 128, 8}, {{1'000'000, 1'000'001, 32, 2'000'000}, 16}}};
    const auto requirements = tree.root / "requirements.json";
    const auto checkpoint = tree.root / "checkpoint-7";
    const auto destination = tree.root / "results";
    auto document = initial_flat_request(path);
    const auto original_request = document.dump();
    files::write_file(requirements, original_request);
    const auto cancelled = app::save_initial_flat_case(checkpoint, path, requirements,
                                                       partition_test::requested_stop_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().failure.code == core::FailureCode::Cancelled);
    CHECK_FALSE(std::filesystem::exists(checkpoint));
    const auto saved = app::save_initial_flat_case(checkpoint, path, requirements);
    if (!saved) {
        INFO(app::case_diagnostic(saved.error()));
        FAIL(static_cast<int>(saved.error().failure.code));
    }
    REQUIRE(std::filesystem::is_directory(checkpoint));
    CHECK_FALSE(std::filesystem::exists(destination));
    CHECK(std::filesystem::file_size(checkpoint / "chunk-resume-budget-v1.bin") == 32);
    CHECK(std::filesystem::file_size(requirements) == original_request.size());
    const auto run = acquire();
    auto pending =
        app::admit_standalone_flat_rhs(run, tree.root / "checkpoint-7", io::SourceId{1}, caps, {});
    REQUIRE(pending);
    flat::CasePgFlatReplay owner;
    const auto solved =
        app::resume_flat_equilibrium(run.view(), std::move(*pending), caps, owner, {});
    if (build_info().uncommitted_changes || build_info().commit == "unknown") {
        REQUIRE_FALSE(solved);
        CHECK(solved.error().code == core::FailureCode::CheckpointIncompatible);
        return;
    }
    INFO((solved ? -1 : static_cast<int>(solved.error().code)));
    REQUIRE(solved);
    CHECK(solved->checkpoint_number == 7);
    CHECK(solved->consumed.started_iterations == 1);
    CHECK(solved->consumed.iteration_limit == 1);
    CHECK(solved->accepted.convergence().converged());
    CHECK(solved->accepted.convergence().exact_zero_correction);
    CHECK(solved->accepted.reduced().projected_rhs().generation() == core::NumericalGeneration{2});
    const auto observations = solved->accepted.observations();
    REQUIRE(observations.size() == 1);
    CHECK(observations.front().id == core::ObservationId{1});
    for (std::size_t axis = 0; axis < 3; ++axis) {
        CHECK(observations.front().values[axis].lower.sign() == 0);
        CHECK(observations.front().values[axis].upper.sign() == 0);
    }

    // Match equal SI requirements by value across a different order and spelling.
    auto& rows = document.at("quantities").get_ref<nlohmann::json::array_t&>();
    std::ranges::reverse(rows);
    for (auto& row : rows) {
        row["si_scale"] = {{"numerator", "3"}, {"denominator", "3"}};
        row["absolute"] = "1e-25";
        row["relative"] = "1e-25";
    }
    files::write_file(requirements, document.dump());
    const auto published = app::resume_case(tree.root / "checkpoint-7", path, requirements);
    if (!published) {
        INFO(app::case_diagnostic(published.error()));
        FAIL(static_cast<int>(published.error().failure.code));
    }
    const auto read = [&](const char* name) {
        std::ifstream file(destination / name, std::ios::binary);
        REQUIRE(file.good());
        return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    };
    CHECK(read("resolved-case.json") == published->resolved_case.text());
    CHECK(read("status.json") == published->result.status());
    CHECK(read("provenance.json") == published->result.provenance());
    const auto csv = read("observations.csv");
    CHECK(std::ranges::count(csv, '\n') == 4);
    for (int axis = 0; axis < 3; ++axis) {
        CHECK(
            csv.contains("0,0,7,0,1," + std::to_string(axis) +
                         ",displacement,m,world,/observations/0/point,,none,two_word,0,0,0,0\r\n"));
    }
}

} // namespace

TEST_CASE("Static recovery admits the acquired Case before SI preparation",
          "[.flat-recovery-wall-budget][FD-08][FD-11][IO4-06][negative][verification]") {
    namespace file = test::reference_file_fixture;
    auto input = case_with_rules();
    input.field("resources").set("maximum_memory_bytes", fixture::json("67108864"));
    const auto wire = input.wire();
    const auto validated = app::validate_case_memory(file::bytes_of(wire), {});
    REQUIRE(validated);
    const auto work = limits();
    const auto caps = fixture_si_limits();

    core::ResourcePlan oversized{67'108'865};
    const auto refused = app::prepare_static_case_recovery_input(*validated, recovery_si_request,
                                                                 caps, work, {}, oversized);
    REQUIRE_FALSE(refused);
    CHECK(refused.error().code == core::FailureCode::ResourceExceeded);
    CHECK(refused.error().operation == core::Operation::Recover);
    const auto& oversized_detail = refused.error().details.resources;
    if (!oversized_detail)
        FAIL("Expected Case memory diagnostics");
    CHECK(oversized_detail->kind == core::ResourceKind::Bytes);
    CHECK(oversized_detail->observed == 67'108'864);
    CHECK(oversized.allocated_bytes() == 0);

    core::ResourcePlan memory{67'108'864};
    const auto time_up = app::prepare_static_case_recovery_input(*validated, recovery_si_request,
                                                                 caps, work, 0, memory);
    REQUIRE_FALSE(time_up);
    CHECK(time_up.error().code == core::FailureCode::ResourceExceeded);
    const auto& timing = time_up.error().details.resources;
    if (!timing)
        FAIL("Expected host wall time diagnostics");
    CHECK(timing->kind == core::ResourceKind::Nanoseconds);
    CHECK(memory.allocated_bytes() == 0);

    auto stopped = work;
    stopped.cancellation = partition_test::requested_stop_token();
    const auto cancelled = app::prepare_static_case_recovery_input(
        *validated, recovery_si_request, fixture_si_limits(stopped.cancellation), stopped, 0,
        memory);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);
    CHECK(memory.allocated_bytes() == 0);

    const auto missing = [](const app::ValidatedCase&, const io::SiCatalog& catalog,
                            const io::SiLimits& policy_limits, core::ResourcePlan& plan,
                            io::SiDiagnostic* diagnostic) noexcept {
        return io::make_si_request(catalog, {}, policy_limits, plan, diagnostic);
    };
    io::SiDiagnostic diagnostic;
    const auto invalid = app::prepare_static_case_recovery_input(*validated, missing, caps, work,
                                                                 {}, memory, &diagnostic);
    REQUIRE_FALSE(invalid);
    CHECK(invalid.error().operation == core::Operation::Recover);
    const auto si_failure = diagnostic.detail();
    if (!si_failure)
        FAIL("Expected SI requirement diagnostics");
    CHECK(si_failure->reason == io::SiReason::MissingRequirement);

    const auto prepared = app::prepare_static_case_recovery_input(
        *validated, recovery_si_request, caps, work, {}, memory, &diagnostic);
    REQUIRE(prepared);
    CHECK_FALSE(diagnostic.detail());
    CHECK(prepared->clock.ready_for(validated->identity, work.cancellation));
    const auto source = fixture::take(prepared->source.source_case());
    CHECK(fixture::same_identity(fixture::take(source.get().identity()), validated->identity));
}

TEST_CASE("Static recovery launch binds the Case origin and effective resources",
          "[.flat-recovery-wall-budget][FD-08][FD-11][IO4-06][negative][verification]") {
    namespace file = test::reference_file_fixture;
    namespace cp = io::detail;
    const file::Tree storage;
    const auto& root = storage.root;
    const auto path = root / "receiving.json";
    auto input = case_with_rules();
    input.field("resources").set("maximum_memory_bytes", fixture::json("67108864"));
    const auto work = limits();
    const auto caps = fixture_si_limits();
    file::write_file(path, input.wire());

    const auto absent = app::prepare_static_case_recovery_launch(app::validate_case_file(path), {},
                                                                 recovery_si_request, caps, work);
    REQUIRE_FALSE(absent);
    CHECK(absent.error().failure.operation == core::Operation::Recover);
    CHECK(absent.error().location == "/restart");

    auto restart = fixture::fragment("Restart");
    restart.set("directory", fixture::string("prior/../checkpoint-1"));
    restart.set("manifest_sha256", fixture::string(std::string(64, '1')));
    input.set("restart", restart);
    const auto wire = input.wire();
    file::write_file(path, wire);
    const auto bytes = file::bytes_of(wire);

    const auto missing_root = app::prepare_static_case_recovery_launch(
        app::validate_case_memory(bytes, {}), {}, recovery_si_request, caps, work);
    REQUIRE_FALSE(missing_root);
    CHECK(missing_root.error().failure.code == core::FailureCode::InvalidInput);
    CHECK(missing_root.error().location == "/restart/directory");

    const auto zero_memory = app::prepare_static_case_recovery_launch(
        app::validate_case_file(path), {0, {}}, recovery_si_request, caps, work);
    REQUIRE_FALSE(zero_memory);
    CHECK(zero_memory.error().failure.code == core::FailureCode::ResourceExceeded);

    const auto from_file = app::prepare_static_case_recovery_launch(
        app::validate_case_file(path), {67'108'865, {}}, recovery_si_request, caps, work);
    const auto from_bytes = app::prepare_static_case_recovery_launch(
        app::validate_case_memory(bytes, root), {32'000'000, {}}, recovery_si_request, caps, work);
    REQUIRE(from_file);
    REQUIRE(from_bytes);
    CHECK(from_file->memory->byte_limit() == 67'108'864);
    CHECK(from_bytes->memory->byte_limit() == 32'000'000);
    CHECK(fixture::same_identity(from_file->validated.identity, from_bytes->validated.identity));
    const auto check_location = [&](const app::StaticCaseRecoveryLaunch& launch) {
        CHECK(launch.prepared.clock.ready_for(launch.validated.identity, work.cancellation));
        const auto view = fixture::take(launch.validated.input.view());
        const auto selected = fixture::take(
            cp::locate_case_checkpoint(view, {4096, 4096, 16}, *launch.memory, {}, nullptr));
        CHECK(selected.number == 1);
        CHECK(selected.directory.text() == "checkpoint-1");
    };
    check_location(*from_file);
    check_location(*from_bytes);
}

namespace {
void flat_recovery_process(bool save, bool physical = false) {
    namespace cp = io::detail;
    namespace cf = coupling::detail;
    namespace files = test::reference_file_fixture;
    using Code = core::FailureCode;
    // The test driver gives each process the same private working directory.
    const auto base = std::filesystem::current_path() / "flat-replay";
    const auto archive = base / "results";
    const auto changed_archive = base / "changed-results";
    if (save) {
        REQUIRE(std::filesystem::create_directory(base));
        REQUIRE(std::filesystem::create_directory(archive));
        REQUIRE(std::filesystem::create_directory(changed_archive));
    }
    const auto read_file = [](const std::filesystem::path& path) {
        std::ifstream stream(path, std::ios::binary);
        REQUIRE(stream.good());
        return std::string{std::istreambuf_iterator<char>{stream}, {}};
    };
    auto memory_owner = std::make_unique<core::ResourcePlan>(fixture::budget);
    auto& memory = *memory_owner;
    auto work = limits();
    work.maximum_scalar_operations = 300'000'000;
    work.maximum_partition_visits = 20'000'000;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto document = physical ? flat_trial_document(FlatCaseTrialCheck::Loaded) : case_with_rules();
    if (physical) {
        constexpr auto forecast = 1024 * maximum_order * maximum_order + 512 * maximum_order;
        document.field("numerics")
            .field("linear")
            .field("backend_memory")
            .set("maximum_bytes", fixture::json(std::to_string(forecast)));
        work.maximum_scalar_operations = 700'000'000;
    } else {
        auto& point = document.field("observations").elements.front();
        point.set("quantity", fixture::string("displacement"));
        point.field("point").set("coordinates", fixture::json("[0.75,0.25,0.5]"));
        document.field("numerics").field("linear").set("backend", fixture::string("sparse_llt"));
    }
    document.field("resources")
        .set("maximum_memory_bytes", fixture::json(std::to_string(fixture::budget)));
    document.field("resources").set("maximum_wall_seconds", fixture::json("7200"));
    const auto reduce = [&](const CasePgChart& prepared, core::ResourcePlan& plan) {
        const auto& chart = prepared.chart();
        const auto id = fixture::take(chart.identity());
        const auto rows = static_cast<std::size_t>(fixture::take(chart.original().info()).columns);
        const auto free = static_cast<std::size_t>(chart.free_columns().front());
        const auto count = 3 * chart.free_columns().size();
        std::vector<pg::PgShellCartesianEnclosure> residual(rows);
        residual[free][1] = {own(Q{-1, 3}, work, plan), own(Q{-1, 3}, work, plan)};
        const NativeRankOneTangent tangent{
            static_cast<std::size_t>(chart.pivots().front().dependent_column), free, id};
        return fixture::take(pg::detail::PgFlatReducedSystem::prepare(
            chart, {id, residual}, tangent, core::NumericalGeneration{71},
            {work, work, work, count, count * count}, workspace, plan));
    };
    constexpr cp::CheckpointRuntimeImageLimits images{512, 512ULL * 1024 * 1024};
    const cp::CheckpointManifestLimits manifest{
        {8192, 8, 256, 128, 64, 32, 4096, {io::ParserAllocationMode::EstimateAdmission, 4'000'000}},
        {4, 2'000'000},
        8,
        2'000'000};
    constexpr cp::CheckpointDirectoryLimits directory{{1'000'000, 1'000'001, 32, 2'000'000}, 16};
    constexpr std::size_t count = cp::checkpoint_fingerprint_members.size();
    const app::CaseCheckpointEnvelopeLimits caps{
        {count + 2, 705}, manifest, {{256, 128, 8}, directory}};
    // Only the Case kind and container schema are production records here.
    std::array<std::byte, count> values{};
    std::array<cp::CheckpointFingerprintRecord, count> records{};
    std::array<cp::CheckpointFingerprintGroup, count> groups{};
    for (std::size_t i = 0; i < count; ++i) {
        values[i] = static_cast<std::byte>(i);
        records[i] = {"test", 1, &values[i],
                      [](const auto& record, cp::CheckpointFingerprintSink& sink) noexcept {
                          return sink.write({static_cast<const std::byte*>(record.source), 1});
                      }};
        groups[i] = {1, std::span{records}.subspan(i, 1)};
    }
    const auto correct = [&](const io::SiCase& current, const CasePgChart& chart,
                             const pg::detail::PgFlatReducedSystem& reduced,
                             core::ResourcePlan& plan,
                             const numerics::PrecisionBuffer<double>& retained,
                             bool following = false) {
        namespace ls = numerics::linear;
        const auto policy =
            fixture::take(cf::prepare_case_pg_flat_newton_policy(current, chart, work, plan));
        auto context = sparse_test::context();
        context.time = 0;
        const std::uint64_t increment = following ? 1 : 0;
        context.trial = core::TrialId{context.trial.value() + increment};
        context.cache.matrix = core::NumericalGeneration{context.cache.matrix.value() + increment};
        context.cache.sparsity =
            core::SparsityGeneration{context.cache.sparsity.value() + increment};
        const ls::SparseOperator matrix{reduced.center(), context};
        const auto scales = fixture::take(policy.scales(reduced.chart(), context));
        const sparse_test::Evaluator no_physical_linear_checks;
        const ls::Precision<double> precision{
            ls::RetainedPrecision{core::NumericalGeneration{74 + increment}},
            {},
            no_physical_linear_checks};

        const ls::Rhs<double> rhs{retained, context, core::RhsGeneration{73 + increment}};
        return fixture::take(pg::detail::solve_pg_flat_correction(
            {matrix, reduced.tangent_radii(), rhs, reduced.original_rhs(), scales}, precision,
            policy.linear_accuracy(core::ObservationId{31}, core::ObservationId{32}),
            policy.linear_limits(), work, plan));
    };
    // The comparison files are test output only and are never checkpoint inputs.
    const auto report = [&](std::string prefix, const io::SiCase& source, const CasePgChart& owner,
                            const pg::detail::PgFlatNewtonCorrection& step,
                            core::ResourcePlan& plan) {
        const auto& stored = step.solution.values();
        const auto& words = std::get<numerics::TwoWord<double>>(stored.storage());
        const auto write = [&](const char* suffix, const auto& plane) {
            const auto bytes = std::as_bytes(plane.values());
            files::write_file(base / (prefix + suffix),
                              {reinterpret_cast<const char*>(bytes.data()), bytes.size()});
        };
        write("-hi.bin", words.hi);
        write("-lo.bin", words.lo);

        // Compare the full Newton candidate before line search. The synthetic
        // tangent does not define a physical potential or an acceptance test.
        const auto& chart = owner.chart();
        const auto id = fixture::take(chart.identity());
        const auto bound = fixture::take(owner.shell_reference(numerics::PatchId{1}, 1));
        const auto reference = bound.patch().reference_coordinates();
        const auto free = chart.free_columns();
        pg::detail::ReferenceArithmetic math{work, plan};
        math.admit(6 * free.size());
        std::vector<pg::PgCartesianExactPosition> delta(free.size()), trial(free.size());
        for (std::size_t i = 0; i < free.size(); ++i) {
            const auto column = static_cast<std::size_t>(free[i]);
            for (std::size_t a = 0; a < 3; ++a) {
                const auto index = 3 * i + a;
                delta[i][a] = pg::detail::pg_flat_correction_entry(stored, index, math);
                CHECK(exact(delta[i][a]) ==
                      Q{words.hi.values()[index]} + Q{words.lo.values()[index]});
                trial[i][a] = math.add(reference[column][a], delta[i][a]);
            }
        }
        const auto direction = fixture::take(chart.tangent({id, delta}, work, workspace, plan));
        const auto candidate = fixture::take(chart.lift({id, trial}, work, workspace, plan));
        REQUIRE(candidate.values().size() == reference.size());
        REQUIRE(direction.values().size() == reference.size());
        std::string coordinates;
        for (std::size_t i = 0; i < reference.size(); ++i)
            for (std::size_t a = 0; a < 3; ++a) {
                const auto value = exact(candidate.values()[i][a]);
                CHECK(value == exact(reference[i][a]) + exact(direction.values()[i][a]));
                coordinates += value.str() + "\n";
            }
        files::write_file(base / (prefix + "-candidate.txt"), coordinates);
        const auto observation = fixture::take(
            cf::CasePgFlatDisplacement::prepare(source, owner, core::ObservationId{1}, work, plan));
        const auto sample =
            fixture::take(observation.recover(owner, {id, candidate.values()}, work, plan));
        const auto action = fixture::take(
            observation.recover_direction(owner, {id, direction.values()}, work, plan));
        std::string displacement;
        for (std::size_t a = 0; a < 3; ++a) {
            const auto value = exact(sample.displacement_metres[a].lower);
            CHECK(value == exact(sample.displacement_metres[a].upper));
            CHECK(value == exact(action.displacement_metres[a].lower));
            CHECK(value == exact(action.displacement_metres[a].upper));
            // The rank-one tangent couples the X pivot with the Y load.
            CHECK((value != 0) == (a < 2));
            displacement += value.str() + "\n";
        }
        files::write_file(base / (prefix + "-displacement.txt"), displacement);
    };
    const auto publish_system = [&](const io::SiCase& original, const CasePgChart& owner,
                                    const pg::detail::PgFlatReducedSystem& system,
                                    core::ResourcePlan& plan) {
        const auto projected = fixture::take(
            cf::encode_checkpoint_flat_projected_rhs(system, manifest.chunk, plan, {}));
        const auto execution = fixture::take(owner.patch(0))->fixed_gram_execution();
        if (!execution)
            FAIL("Fixed numerical chart has no Gram observations");
        const auto workers = fixture::take(
            cp::encode_checkpoint_pg_gram_execution(*execution, manifest.chunk, plan, {}));
        const auto environment = fixture::take(
            cf::capture_checkpoint_process_environment(images, manifest.chunk, plan, {}));
        const auto fingerprints = fixture::take(cp::frame_case_checkpoint_fingerprints(
            original, groups, caps.fingerprints, core::Operation::SaveCheckpoint, {}));
        const auto publish = [&](std::uint64_t number, const cp::CheckpointChunk& high,
                                 const cp::CheckpointChunk& low,
                                 const cp::CheckpointChunk& controls) {
            const std::array chunks{
                cp::NamedCheckpointChunk{cp::checkpoint_build_record_name, environment.build},
                cp::NamedCheckpointChunk{cp::checkpoint_runtime_images_name, environment.images},
                cp::NamedCheckpointChunk{cp::checkpoint_thread_controls_name, environment.caller},
                cp::NamedCheckpointChunk{cp::checkpoint_pg_gram_execution_name, controls},
                cp::NamedCheckpointChunk{cf::checkpoint_flat_projected_rhs_high_name, high},
                cp::NamedCheckpointChunk{cf::checkpoint_flat_projected_rhs_low_name, low}};
            REQUIRE(cp::save_checkpoint_directory(base, number, chunks, fingerprints, manifest,
                                                  {8, 1'000'000, 2'000'000}, plan, {}));
        };
        publish(1, projected.high, projected.low, workers);
        const auto& expected =
            std::get<numerics::TwoWord<double>>(system.projected_rhs().storage());
        const auto lower = expected.lo.values();
        REQUIRE(lower[1] == 0x1.5555555555555p-56);
        std::vector<double> altered(lower.begin(), lower.end());
        altered.at(1) = std::bit_cast<double>(std::bit_cast<std::uint64_t>(lower[1]) ^ 1);
        const std::array shape{system.projected_rhs().shape().rows};
        const auto changed = fixture::take(cp::CheckpointChunk::encode(
            shape, std::span<const double>{altered}, manifest.chunk, plan, {}));
        publish(2, projected.high, changed, workers);
        auto decoded = fixture::take(workers.decode(plan, {}));
        const auto words = std::get<core::PlannedBuffer<std::uint64_t>>(decoded).values();
        std::vector<std::uint64_t> fields(words.begin(), words.end());
        fields.at(8) ^= 1; // Change only the first Gram task's flush-to-zero flag.
        const std::array worker_shape{static_cast<core::Index>(fields.size())};
        const auto other_workers = fixture::take(cp::CheckpointChunk::encode(
            worker_shape, std::span<const std::uint64_t>{fields}, manifest.chunk, plan, {}));
        publish(3, projected.high, changed, other_workers);

        for (const bool upper : {false, true}) {
            CAPTURE(upper);
            const auto plane = upper ? expected.hi.values() : expected.lo.values();
            std::vector<double> invalid(plane.begin(), plane.end());
            invalid.back() = std::bit_cast<double>(std::uint64_t{0xfff0000000000000ULL});
            const auto bad = fixture::take(cp::CheckpointChunk::encode(
                shape, std::span<const double>{invalid}, manifest.chunk, plan, {}));
            const auto number = upper ? 4U : 5U;
            publish(number, upper ? bad : projected.high, upper ? projected.low : bad, workers);
            const auto loaded = fixture::take(cp::read_checkpoint_directory(
                base / ("checkpoint-" + std::to_string(number)), io::SourceId{91}, fingerprints,
                manifest, directory, plan, {}));
            const auto result = cf::read_checkpoint_flat_projected_rhs(
                loaded, system, core::NumericalGeneration{72}, manifest.chunk, plan, {});
            REQUIRE_FALSE(result);
            CHECK(result.error().code == Code::CheckpointCorrupt);
            CHECK(system.projected_rhs().generation() == core::NumericalGeneration{71});
        }
        // Complete XYZ triples alone cannot establish the number of free
        // columns. Keep both planes synchronized and rehash the actual bytes.
        REQUIRE(owner.chart().free_columns().size() == 72);
        for (const core::Index rows : {213, 219}) {
            CAPTURE(rows);
            const auto resize = [&](std::span<const double> components) {
                std::vector<double> copy(components.begin(), components.end());
                copy.resize(static_cast<std::size_t>(rows), 0.0);
                return fixture::take(cp::CheckpointChunk::encode(
                    std::array{rows}, std::span<const double>{copy}, manifest.chunk, plan, {}));
            };
            const auto high = resize(expected.hi.values());
            const auto low = resize(expected.lo.values());
            const auto number = static_cast<std::uint64_t>(rows);
            publish(number, high, low, workers);
            const auto loaded = fixture::take(cp::read_checkpoint_directory(
                base / ("checkpoint-" + std::to_string(rows)), io::SourceId{91}, fingerprints,
                manifest, directory, plan, {}));
            const auto mismatch = cf::read_checkpoint_flat_projected_rhs(
                loaded, system, core::NumericalGeneration{72}, manifest.chunk, plan, {});
            REQUIRE_FALSE(mismatch);
            CHECK(mismatch.error().code == Code::CheckpointIncompatible);
            CHECK(system.projected_rhs().generation() == core::NumericalGeneration{71});
        }
    };
    const auto advance_physical = [&](const app::StaticCaseRecoveryLaunch& run,
                                      const std::filesystem::path& selected) {
        using namespace coupling::detail;
        const auto& source = run.prepared.source;
        const auto& clock = run.prepared.clock;
        auto& plan = *run.memory;
        const auto* launch = save ? nullptr : &run;
        auto explicit_caps = caps;
        explicit_caps.fingerprints = {count + 4, 2'000'000};
        std::optional<app::PendingFlatRhs> pending;
        if (launch) {
            const auto preflight = [&] {
                return app::admit_standalone_flat_rhs(run, selected, io::SourceId{91},
                                                      explicit_caps, {});
            };
            auto snapshot = preflight();
            INFO((snapshot ? -1 : static_cast<int>(snapshot.error().code)));
            REQUIRE(snapshot);
            pending.emplace(std::move(*snapshot));
        }
        const auto policy_limits = fixture::take(clock.resume_limits());
        std::optional<app::ResumeBudget> budget;
        if (save)
            budget.emplace(fixture::take(
                app::ResumeBudget::restore({policy_limits.wall_ns, 0, policy_limits.iterations, 0},
                                           {0, false}, policy_limits, clock.elapsed_ns(), {})));
        const auto width = own(Q{1, 1'000'000'000}, work, plan);
        const CasePgFlatTrialLimits trial_limits{work, work, 32, 10};
        CasePgFlatReplay replay;
        struct BeforeTangent {
            unsigned calls;
            const app::StaticCaseRecoveryClock& clock;
            std::optional<app::ResumeBudget>& budget;
            const std::optional<app::PendingFlatRhs>& pending;
        };
        BeforeTangent before_tangent{0, clock, budget, pending};
        const CasePgFlatReplayBoundary boundary{
            &before_tangent, [](void* context) noexcept -> core::Result<void> {
                auto& hook = *static_cast<BeforeTangent*>(context);
                ++hook.calls;
                if (!hook.budget)
                    return hook.clock.admit(hook.pending->execution_limit_ns);
                return hook.budget->enter_newton(hook.clock.elapsed_ns(), {});
            }};
        auto state = with_placement_rule(
            work, plan, 1, {},
            [&](const CasePgRuleBinding& rule, const CasePgChartLimits& chart_limits) {
                CasePgFlatReplayLimits caps_for_trial{
                    chart_limits,
                    {128, width, CasePgLateralTractionSumMode::ExactFlatWhenRational},
                    {work, 4, 64, 64, 64, 4096},
                    trial_limits,
                    {work, work, work, maximum_order, maximum_order * maximum_order},
                    maximum_order * (maximum_order + 1) / 2};
                const auto prepare = [&] {
                    return replay.prepare(source, rule, caps_for_trial,
                                          core::NumericalGeneration{71}, workspace, plan,
                                          &boundary);
                };
                caps_for_trial.trial.arithmetic.cancellation =
                    partition_test::requested_stop_token();
                const auto bytes = plan.allocated_bytes();
                const auto cancelled = prepare();
                REQUIRE_FALSE(cancelled);
                CHECK(cancelled.error().code == Code::Cancelled);
                CHECK(plan.allocated_bytes() == bytes);
                CHECK(before_tangent.calls == 0);
                caps_for_trial.trial.arithmetic.cancellation = work.cancellation;
                auto ready = fixture::take(prepare());
                const auto duplicate = prepare();
                REQUIRE_FALSE(duplicate);
                CHECK(duplicate.error().code == Code::StaleGeneration);
                CHECK(before_tangent.calls == 1);
                return ready;
            });
        const auto& owner = state.chart;
        const auto& seed = state.seed;
        const auto& system = state.system();
        test::flat_checkpoint::check_groups(source, state);
        const std::array inputs{state.patch.trial_input()};
        CHECK(exact(seed.trial().potential().lower) <= Q{-1, 25});
        CHECK(exact(seed.trial().potential().upper) >= Q{-1, 25});
        const auto order = 3 * seed.placement().values.size();
        std::optional<numerics::PrecisionBuffer<double>> projection;
        const app::StandaloneFlatInput accepted_input{run.view(), state};
        if (launch) {
            auto restored = app::recover_standalone_flat_rhs(accepted_input, std::move(*pending),
                                                             core::NumericalGeneration{72},
                                                             explicit_caps, images, {});
            if (build_info().uncommitted_changes || build_info().commit == "unknown") {
                REQUIRE_FALSE(restored);
                CHECK(restored.error().code == Code::CheckpointIncompatible);
                return;
            }
            INFO((restored ? -1 : static_cast<int>(restored.error().code)));
            REQUIRE(restored);
            CHECK(restored->checkpoint_number == 1);
            budget.emplace(restored->budget);
            projection.emplace(std::move(restored->projection));
        } else {
            REQUIRE(app::save_standalone_flat_rhs(accepted_input, *budget, base, 1, explicit_caps,
                                                  images, {8, 1'000'000, 2'000'000}, {}));
        }
        CHECK(fixture::take(budget->snapshot(clock.elapsed_ns(), {})).started_iterations == 1);
        const auto correction =
            correct(source, owner, system, plan, projection ? *projection : system.projected_rhs());
        if (projection) {
            // A correction for the restored generation cannot advance the old system.
            const auto stale = seed.advance(source, owner, inputs, system, correction, trial_limits,
                                            workspace, plan);
            REQUIRE_FALSE(stale);
            CHECK(stale.error().code == Code::StaleGeneration);
            REQUIRE(state.restore_rhs(std::move(*projection), {}));
            const auto repeated = CaseFlatCheckpointGroups::prepare(source, state, plan,
                                                                    core::Operation::Recover, {});
            REQUIRE_FALSE(repeated);
            CHECK(repeated.error().code == Code::StaleGeneration);
            CHECK(system.projected_rhs().generation() == core::NumericalGeneration{72});
        }
        const auto product = fixture::take(solve_flat_replay_correction(source, state, work, plan));
        const auto& expected_words =
            std::get<numerics::TwoWord<double>>(correction.solution.values().storage());
        const auto& actual_words =
            std::get<numerics::TwoWord<double>>(product.solution.values().storage());
        const auto bits = [](double value) { return std::bit_cast<std::uint64_t>(value); };
        REQUIRE(std::ranges::equal(expected_words.hi.values(), actual_words.hi.values(), {}, bits,
                                   bits));
        REQUIRE(std::ranges::equal(expected_words.lo.values(), actual_words.lo.values(), {}, bits,
                                   bits));
        auto result =
            seed.advance(source, owner, inputs, system, product, trial_limits, workspace, plan);
        INFO((result ? -1 : static_cast<int>(result.error().code)));
        REQUIRE(result);
        CHECK(exact(result->accepted_step()) > 0);
        CHECK(exact(result->trial().potential().upper) < exact(seed.trial().potential().lower));
        const auto observation = fixture::take(
            CasePgFlatDisplacement::prepare(source, owner, core::ObservationId{1}, work, plan));
        const auto value =
            fixture::take(observation.recover(owner, result->placement(), work, plan));
        CHECK(value.displacement_metres[0].lower.sign() > 0);
        const std::string prefix = launch ? "received/file" : "continuous";
        std::string output;
        const auto append = [&](const auto& interval) {
            output += exact(interval.lower).str() + "\n" + exact(interval.upper).str() + "\n";
        };
        const auto snapshot = [&](const CasePgFlatIterate& iterate, const auto& observed) {
            output = exact(iterate.accepted_step()).str() + "\n";
            for (const auto& row : iterate.placement().values)
                for (const auto& component : row)
                    output += exact(component).str() + "\n";
            append(iterate.trial().potential());
            for (const auto& component : observed.displacement_metres)
                append(component);
        };
        snapshot(*result, value);
        const auto accepted = output;
        files::write_file(base / (prefix + "-accepted.txt"), accepted);

        // Advance the physical linearization with the actual parent observation,
        // as in the second iteration of solve_case_pg_flat_equilibrium.
        const auto before = fixture::take(observation.recover(owner, seed.placement(), work, plan));
        const auto& trial = result->trial();
        REQUIRE(budget->enter_newton(clock.elapsed_ns(), {}));
        CHECK(fixture::take(budget->snapshot(clock.elapsed_ns(), {})).started_iterations == 2);
        const auto next_tangent = fixture::take(trial.assemble_native_tangent(
            order * (order + 1) / 2, work, plan, pg::detail::PgFlatTangentAssembly::BoundedDyadic));
        const auto next_system = fixture::take(pg::detail::PgFlatReducedSystem::prepare(
            owner.chart(), trial.residual(), next_tangent, core::NumericalGeneration{73},
            {work, work, work, order, order * order}, workspace, plan));
        const auto next =
            correct(source, owner, next_system, plan, next_system.projected_rhs(), true);
        const auto policy =
            fixture::take(prepare_case_pg_flat_newton_policy(source, owner, work, plan));
        const auto check =
            fixture::take(CasePgFlatConvergence::prepare(source, policy, work, plan));
        const auto parent_id = correction.solution.certificate().context().trial;
        const auto current_id = next.solution.certificate().context().trial;
        CHECK(current_id.value() == parent_id.value() + 1);
        const std::array prior{
            CasePgFlatConvergenceObservation{before.id, before.displacement_metres}};
        const std::array latest{
            CasePgFlatConvergenceObservation{value.id, value.displacement_metres}};
        const CasePgFlatConvergenceSamples current_sample{policy.source(), next_system.chart(),
                                                          current_id, latest};
        const auto evaluate = [&](core::TrialId previous_id) {
            const CasePgFlatConvergenceSamples previous_sample{policy.source(), next_system.chart(),
                                                               previous_id, prior};
            return check.evaluate(policy, owner.chart(), result->placement(), next_system, {}, next,
                                  current_sample, &previous_sample, work, work, workspace, plan);
        };
        const auto repeated = evaluate(current_id);
        REQUIRE_FALSE(repeated);
        CHECK(repeated.error().code == Code::StaleGeneration);
        const auto status = fixture::take(evaluate(parent_id));
        CHECK_FALSE(status.converged());
        CHECK_FALSE(status.force);
        CHECK_FALSE(status.correction);
        CHECK_FALSE(status.observations);
        CHECK(status.constraints);
        CHECK(status.first_failed_observation == core::ObservationId{1});
        output.clear();
        for (const auto& row : inputs.front().force.newtons.values())
            for (const auto& component : row)
                append(component);
        for (const auto& row : trial.residual().values)
            for (const auto& component : row)
                append(component);
        for (const auto& component : next_system.original_rhs())
            append(component);
        output += exact(status.scaled_force_upper).str() + "\n";
        output += exact(status.scaled_correction).str() + "\n";
        files::write_file(base / (prefix + "-following.txt"), output);
        std::string planes;
        for (const auto* buffer : {&next_system.projected_rhs(), &next.solution.values()}) {
            const auto& words = std::get<numerics::TwoWord<double>>(buffer->storage());
            for (const auto* plane : {&words.hi, &words.lo}) {
                const auto bytes = std::as_bytes(plane->values());
                planes.append(reinterpret_cast<const char*>(bytes.data()), bytes.size());
            }
        }
        files::write_file(base / (prefix + "-following.bin"), planes);

        // Keep the accepted parent and its observation intact on every refusal.
        REQUIRE(policy.newton().maximum_iterations > 2);
        const auto charged = plan.allocated_bytes();
        const auto stale = result->advance(source, owner, inputs, next_system, correction,
                                           trial_limits, workspace, plan);
        REQUIRE_FALSE(stale);
        CHECK(stale.error().code == Code::StaleGeneration);
        auto cancelled_limits = trial_limits;
        cancelled_limits.arithmetic.cancellation = partition_test::requested_stop_token();
        const auto cancelled = result->advance(source, owner, inputs, next_system, next,
                                               cancelled_limits, workspace, plan);
        REQUIRE_FALSE(cancelled);
        CHECK(cancelled.error().code == Code::Cancelled);
        CHECK(plan.allocated_bytes() == charged);
        core::ResourcePlan exhausted{0};
        const auto refused = result->advance(source, owner, inputs, next_system, next, trial_limits,
                                             workspace, exhausted);
        REQUIRE_FALSE(refused);
        CHECK(refused.error().code == Code::ResourceExceeded);
        CHECK(exhausted.allocated_bytes() == 0);
        if (launch) {
            const auto expired = launch->prepared.clock.admit(0);
            REQUIRE_FALSE(expired);
            CHECK(expired.error().code == Code::ResourceExceeded);
            REQUIRE(launch->prepared.clock.admit());
        }
        const auto verify_parent = [&] {
            const auto observed =
                fixture::take(observation.recover(owner, result->placement(), work, plan));
            snapshot(*result, observed);
            CHECK(accepted == output);
        };
        verify_parent();
        const auto advanced = result->advance(source, owner, inputs, next_system, next,
                                              trial_limits, workspace, plan);
        INFO((advanced ? -1 : static_cast<int>(advanced.error().code)));
        REQUIRE(advanced);
        CHECK(exact(advanced->trial().potential().upper) < exact(trial.potential().lower));
        const auto observed =
            fixture::take(observation.recover(owner, advanced->placement(), work, plan));
        if (launch)
            REQUIRE(launch->prepared.clock.admit());
        snapshot(*advanced, observed);
        const auto consumed = fixture::take(budget->snapshot(clock.elapsed_ns(), {}));
        REQUIRE(consumed.iteration_limit >= consumed.started_iterations);
        files::write_file(base / (prefix + "-remaining.txt"),
                          std::to_string(consumed.iteration_limit - consumed.started_iterations));
        files::write_file(base / (prefix + "-second.txt"), output);
        CHECK(plan.allocated_bytes() > charged);
        verify_parent();
    };
    const auto original_path = base / "original.json";
    if (save)
        files::write_file(original_path, document.wire());
    if (physical && !save) {
        REQUIRE(std::filesystem::create_directory(base / "received"));
        const auto receiving = app::prepare_standalone_static_case(
            base / "checkpoint-1", original_path, base / "requirements.json", {}, work);
        INFO((receiving ? "" : std::string{receiving.error().stage} + receiving.error().location));
        REQUIRE(receiving);
        advance_physical(receiving->launch, receiving->checkpoint);
        return;
    }
    auto saved = app::validate_case_file(original_path);
    REQUIRE(saved);
    constexpr cp::ResolvedCaseDocumentLimits output{100000, 2000000, 64000000};
    const app::StaticCaseSiRequirements altered_policy =
        [](const app::ValidatedCase&, const io::SiCatalog& catalog, const io::SiLimits& bounds,
           core::ResourcePlan& plan, io::SiDiagnostic* diagnostic) noexcept {
            return fixture_si_request(catalog, bounds, plan, diagnostic, true);
        };
    if (save) {
        auto saved_input = fixture::take(app::prepare_static_case_recovery_input(
            *saved, recovery_si_request, fixture_si_limits(), work, {}, memory));
        const auto& original = saved_input.source;
        const auto publish_results = [&](const std::filesystem::path& folder,
                                         const io::SiCase& source) {
            const auto bundle = fixture::take(cp::write_resolved_result_documents(
                source, fixture::take(cp::ResultStatus::completed()), output, 2000000, memory, {}));
            files::write_file(folder / "status.json", bundle.result.status());
            files::write_file(folder / "provenance.json", bundle.result.provenance());
            files::write_file(folder / "resolved-case.json", bundle.resolved_case.text());
        };
        const auto changed_saved = fixture::take(app::prepare_static_case_recovery_input(
            *saved, altered_policy, fixture_si_limits(), work, {}, memory));
        publish_results(archive, original);
        publish_results(changed_archive, changed_saved.source);
        if (physical) {
            const app::StaticCaseRecoveryLaunch run{std::move(*saved), std::move(saved_input),
                                                    std::move(memory_owner)};
            advance_physical(run, base / "checkpoint-1");
            return;
        }
        const auto owner = prepare_placement_chart(original, work, workspace, memory);
        const auto system = reduce(owner, memory);
        publish_system(original, owner, system, memory);
        const auto baseline = correct(original, owner, system, memory, system.projected_rhs());
        report("continuous", original, owner, baseline, memory);
        return;
    }
    REQUIRE(std::filesystem::create_directory(base / "received"));
    enum class Replay : std::uint8_t { Normal, StaleArchive, ChangedBudget, Foreign };
    std::size_t corrections = 0;
    const auto replay = [&](unsigned number, bool file, bool cross,
                            Replay variant = Replay::Normal) {
        CAPTURE(number, file, cross);
        auto restart = fixture::fragment("Restart");
        const std::string name = "checkpoint-" + std::to_string(number);
        std::ifstream stream(base / name / "manifest.json", std::ios::binary);
        REQUIRE(stream.good());
        const std::string bytes{std::istreambuf_iterator<char>{stream}, {}};
        std::string hex;
        constexpr std::string_view digits = "0123456789abcdef";
        for (const auto byte : cp::source_digest(files::bytes_of(bytes)).bytes) {
            const auto value = std::to_integer<unsigned>(byte);
            hex.push_back(digits[value >> 4]);
            hex.push_back(digits[value & 15]);
        }
        restart.set("directory", fixture::string(name));
        restart.set("manifest_sha256", fixture::string(hex));
        if (cross) {
            restart.set("compatibility", fixture::string("qualified_cross_environment"));
            restart.field("budget").elements.push_back(
                document.field("observations").elements.at(0).field("budget"));
        }
        document.set("restart", std::move(restart));
        auto candidate = document;
        if (variant == Replay::Foreign)
            candidate.field("model")
                .field("geometry")
                .elements.front()
                .set("reference_length", fixture::json("3"));
        const auto wire = number == 1 && !cross && variant == Replay::Normal
                              ? read_file(base / "receiving.json")
                              : candidate.wire();
        files::write_file(base / "case.json", wire);
        auto input = file ? app::validate_case_file(base / "case.json")
                          : app::validate_case_memory(files::bytes_of(wire), base);
        REQUIRE(input);
        files::write_file(base / "case.json", "{}");
        const auto launch =
            cross ? app::prepare_static_case_recovery_launch(
                        std::move(input), {}, recovery_si_request, fixture_si_limits(), work)
                  : app::prepare_verified_static_case_replay(
                        std::move(input),
                        {*saved,
                         variant == Replay::StaleArchive || variant == Replay::ChangedBudget
                             ? changed_archive
                             : archive,
                         variant == Replay::ChangedBudget ? altered_policy : recovery_si_request,
                         output},
                        {}, recovery_si_request, fixture_si_limits(), work);
        if (variant != Replay::Normal) {
            REQUIRE_FALSE(launch);
            CHECK(launch.error().failure.operation == core::Operation::Recover);
            if (variant == Replay::StaleArchive) {
                CHECK(launch.error().stage == "resolved-case.json");
                CHECK(launch.error().failure.code == Code::InvalidInput);
            } else {
                CHECK(launch.error().stage == "saved SI quantities");
                CHECK(launch.error().failure.code == Code::CheckpointIncompatible);
            }
            return;
        }
        REQUIRE(launch);
        const auto& current = launch->prepared.source;
        auto& plan = *launch->memory;
        const auto chart = prepare_placement_chart(current, work, workspace, plan);
        auto reduced = reduce(chart, plan);
        cp::CaseCheckpointDirectoryDiagnostic diagnostic;
        const auto read = [&](core::NumericalGeneration generation) {
            return app::recover_flat_rhs({*launch, chart, reduced, groups}, io::SourceId{91},
                                         generation, caps, images, {}, &diagnostic);
        };
        const core::NumericalGeneration fresh{72};
        const auto result = read(fresh);
        if (cross || number == 3 || build_info().uncommitted_changes ||
            build_info().commit == "unknown") {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == Code::CheckpointIncompatible);
            CHECK(diagnostic.pointer() == "/restart/compatibility");
        } else if (number == 2) {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == Code::CheckpointIncompatible);
            CHECK(diagnostic.pointer() == "/restart/directory");
        } else {
            REQUIRE(result);
            CHECK(diagnostic.pointer().empty());
            CHECK(result->generation() == fresh);
            const auto& restored = std::get<numerics::TwoWord<double>>(result->storage());
            constexpr std::size_t expected_rows = 216;
            REQUIRE(restored.hi.values().size() == expected_rows);
            REQUIRE(restored.lo.values().size() == expected_rows);
            // The exact free-column projection is 1/3 at row one and zero elsewhere.
            for (std::size_t row = 0; row < expected_rows; ++row) {
                CHECK(std::bit_cast<std::uint64_t>(restored.hi.values()[row]) ==
                      std::bit_cast<std::uint64_t>(row == 1 ? 0x1.5555555555555p-2 : 0.0));
                CHECK(std::bit_cast<std::uint64_t>(restored.lo.values()[row]) ==
                      std::bit_cast<std::uint64_t>(row == 1 ? 0x1.5555555555555p-56 : 0.0));
            }
            const auto reject = [&](bool high, core::NumericalGeneration generation, Code failure,
                                    const std::stop_token& stop = {}) {
                const auto plane = [&](const auto& source, bool change) {
                    std::vector<double> copy(source.values().begin(), source.values().end());
                    if (change)
                        copy.at(1) =
                            std::bit_cast<double>(std::bit_cast<std::uint64_t>(copy.at(1)) ^ 1);
                    return fixture::take(numerics::DenseMatrix<double>::copy(
                        result->shape(), copy, plan, core::Operation::Recover));
                };
                const bool alter = failure == Code::CheckpointIncompatible;
                auto wrong = fixture::take(numerics::PrecisionBuffer<double>::two_word(
                    plane(restored.hi, alter && high), plane(restored.lo, alter && !high),
                    generation));
                const auto rejected = std::move(reduced).with_restored_rhs(std::move(wrong), stop);
                REQUIRE_FALSE(rejected);
                CHECK(rejected.error().code == failure);
                // NOLINTNEXTLINE(bugprone-use-after-move): rejection preserves the source system.
                CHECK(reduced.projected_rhs().generation() == core::NumericalGeneration{71});
            };
            reject(true, fresh, Code::CheckpointIncompatible);
            reject(false, fresh, Code::CheckpointIncompatible);
            reject(false, reduced.projected_rhs().generation(), Code::StaleGeneration);
            // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
            std::stop_source stop;
            stop.request_stop();
            reject(false, fresh, Code::Cancelled, stop.get_token());
            const auto solve = [&](const numerics::PrecisionBuffer<double>& retained) {
                return correct(current, chart, reduced, plan, retained);
            };
            ++corrections;
            const auto resumed = solve(*result);
            const auto continuous = solve(reduced.projected_rhs());
            const auto& certificate = resumed.solution.certificate();
            CHECK(certificate.rhs_generation() == core::RhsGeneration{73});
            CHECK(certificate.rhs_buffer_generation() == fresh);
            const auto& lhs =
                std::get<numerics::TwoWord<double>>(resumed.solution.values().storage());
            report(file ? "received/file" : "received/memory", current, chart, resumed, plan);
            const auto& rhs =
                std::get<numerics::TwoWord<double>>(continuous.solution.values().storage());
            CHECK(
                std::ranges::equal(std::as_bytes(lhs.hi.values()), std::as_bytes(rhs.hi.values())));
            CHECK(
                std::ranges::equal(std::as_bytes(lhs.lo.values()), std::as_bytes(rhs.lo.values())));
            const auto stale = read(reduced.projected_rhs().generation());
            REQUIRE_FALSE(stale);
            CHECK(stale.error().code == Code::StaleGeneration);
        }
    };
    replay(1, true, false, Replay::StaleArchive);
    replay(1, false, false, Replay::ChangedBudget);
    replay(1, true, false, Replay::Foreign);
    CHECK(corrections == 0);
    replay(2, true, false);
    replay(3, false, false);
    replay(1, true, true);
    replay(1, true, false);
    replay(1, false, false);
    if (!build_info().uncommitted_changes && build_info().commit != "unknown")
        CHECK(corrections == 2);
}
} // namespace

TEST_CASE("Save a loaded flat Case before the first physical Newton correction",
          "[.flat-physical-save][FD-08][FD-09][IO4-06][R-05][integration][verification]") {
    flat_recovery_process(true, true);
}

TEST_CASE(
    "Accept the first physical Newton trial after process exit and relocation",
    "[.flat-physical-read][FD-08][FD-09][IO4-06][R-05][integration][verification][negative]") {
    flat_recovery_process(false, true);
}

TEST_CASE("Save a flat Case checkpoint and the uninterrupted Newton correction",
          "[.flat-recovery-save][FD-08][FD-09][IO4-06][R-05][integration][verification]") {
    flat_recovery_process(true);
}

TEST_CASE(
    "A fresh process restores the flat force only after matching Gram execution",
    "[.flat-recovery-read][FD-08][FD-09][IO4-06][R-05][integration][verification][negative]") {
    flat_recovery_process(false);
}
#endif
