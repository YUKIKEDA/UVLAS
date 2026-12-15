#include "coupling/pg_beam_rest_shell.hpp"
#include "pg_beam_mixed_input.hpp"
#include "pg_beam_modal.hpp"
#include "pg_flat_elastic_action.hpp"

namespace {
using namespace pg_mixed_input;
void check_shell(const PgPreparedPatch& patch, const pg_mixed::Model& data,
                 const pg_mixed::Rule& rule, const PgReferenceLimits& limits,
                 core::ResourcePlan& plan, Fixture& f) {
    using namespace uvlas::structure::detail;
    const auto density = f.r("2");
    const auto law = take(PgShellElasticLaw::prepare(PgIsotropicElasticity{f.r("1000"), f.r("0")},
                                                     density, limits, plan));
    const auto moments = take(PgFlatMoments::prepare(limits, plan));
    const auto identity = take(patch.info()).identity;
    const auto reference = patch.reference_coordinates();
    const auto placement =
        take(PgFlatPlacement::prepare(patch, {identity, reference}, limits, plan));
    const auto direction =
        take(PgFlatPlacement::prepare_direction(patch, {identity, reference}, limits, plan));
    const auto& part = partition(patch);
    const auto volumes = take(part.volumes());
    const auto layers = take(part.layers());
    std::vector<std::array<Q, 3>> inertia(reference.size()), stiffness(reference.size());
    Q total{};
    for (std::size_t j = 0; j < volumes.size(); ++j) {
        const auto index = static_cast<core::Index>(j);
        const auto layer = layers[static_cast<std::size_t>(volumes[j].layer)].id;
        const auto mass =
            take(direction.mass_volume(patch, index, layer, density, moments, limits, plan));
        total += q(mass.mass_kg);
        const auto state = take(placement.gradient(patch, index, limits, plan));
        const auto probe = take(direction.gradient(patch, index, limits, plan));
        const auto action = take(integrate_pg_flat_original_elastic_action(
            patch, moments, law, state, &probe, limits, plan));
        if (!action.original_tangent_action) {
            FAIL("Missing shell tangent action");
            return;
        }
        for (std::size_t i = 0; i < reference.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                const auto& force = action.original_force.values()[i][k];
                REQUIRE(force.lower.sign() == 0);
                REQUIRE(force.upper.sign() == 0);
                inertia[i][k] += q(mass.action_kg_metres.values()[i][k]);
                stiffness[i][k] += q(action.original_tangent_action->values()[i][k]);
            }
    }
    CHECK(total == Q(1) / 5);
    using pg_mixed::M;
    const auto n = data.reference.rows();
    const M modal_mass =
        rule.values.transpose() * (2 * rule.weights).asDiagonal() * (rule.values * data.reference);
    M tangent = M::Zero(6 + 3 * n, 6 + 3 * n);
    pg_mixed::V residual = pg_mixed::V::Zero(6 + 3 * n);
    pg_mixed::shell(rule, M::Zero(n, 3), tangent, residual);
    CHECK(residual.isZero(0.0));
    pg_mixed::V coordinates = pg_mixed::V::Zero(6 + 3 * n);
    for (Eigen::Index i = 0; i < n; ++i)
        coordinates.segment<3>(6 + 3 * i) = data.reference.row(i).transpose();
    const pg_mixed::V action = tangent * coordinates;
    double mass_error = 0, force_error = 0;
    for (std::size_t i = 0; i < reference.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k) {
            mass_error = std::max(mass_error, std::abs(inertia[i][k].convert_to<double>() -
                                                       modal_mass(static_cast<Eigen::Index>(i),
                                                                  static_cast<Eigen::Index>(k))));
            force_error =
                std::max(force_error, std::abs(stiffness[i][k].convert_to<double>() -
                                               action[static_cast<Eigen::Index>(6 + 3 * i + k)]));
        }
    CAPTURE(mass_error, force_error);
    CHECK(mass_error < 1e-12);
    CHECK(force_error < 1e-8);
}
} // namespace
TEST_CASE("Beam and plate spectra agree under attachment elimination and original constraints",
          "[.beam-pg-modes][V-JOINT][V-PG][V-BEAM][BM-D01][BM-D03][CN-D02][CN-D03][CN-D04][SH-D05]["
          "EIG-03][N4-07]["
          "verification]") {
    with_model([](Fixture& f, const auto& x, const auto&, const pg_mixed::Model& data,
                  const Selection&, const PgReferenceLimits& limits, core::ResourcePlan& plan) {
        const auto rule = pg_mixed::prepare(data);
        check_shell(x.patch, data, rule, limits, plan, f);
        pg_mixed::check_series(data, rule);
    });
}

TEST_CASE("A prepared rigid trace and flat patch supply the joined beam spectrum",
          "[.beam-pg-prepare][V-JOINT][V-PG][V-BEAM][BM-D01][BM-D03][CN-D02][CN-D03][CN-D04][SH-"
          "D05][EIG-03][N4-07][SI-D05][verification][negative]") {
    with_model([](Fixture& f, const auto& x, const auto&, const pg_mixed::Model& data,
                  const Selection&, const PgReferenceLimits& limits, core::ResourcePlan& plan) {
        core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
        const auto law = take(PgShellElasticLaw::prepare(
            PgIsotropicElasticity{f.r("1000"), f.r("0")}, f.r("2"), limits, plan));
        using namespace uvlas::structure::detail;
        const auto lambda = f.r("-1"), twice_mu = f.r("3");
        const PgFlatRestViscosity viscosity{lambda, twice_mu};
        const auto id_patch = take(x.patch.info()).identity;
        const auto rest = take(PgFlatPlacement::prepare(
            x.patch, {id_patch, x.patch.reference_coordinates()}, limits, plan));
        const auto state = take(rest.gradient(x.patch, 0, limits, plan));
        const auto moments = take(PgFlatMoments::prepare(limits, plan));
        const Q volume =
            q(moments.plane()[0]) * q(moments.depth()[0]) * q(state.jacobian_cubic_metres);
        REQUIRE(volume > 0);
        const auto check_rates = [&](const auto& l, const auto& twice_shear) {
            const Q s = q(twice_shear), bulk = 3 * q(l) + s;
            const auto rates = PgFlatTangentMoments::prepare_viscosity(moments, {l, twice_shear},
                                                                       state, limits, plan);
            if (s < 0 || bulk < 0) {
                REQUIRE_FALSE(rates);
                CHECK(rates.error().code == core::FailureCode::InvalidInput);
                return;
            }
            REQUIRE(rates);
            const auto work = [&](const std::array<int, 9>& v) {
                Q total{};
                for (unsigned i = 0; i < 9; ++i)
                    for (unsigned j = 0; j < 9; ++j)
                        total += v[i] * q(take(rates->moment({i, j, 0, 0, 0})).get()) * v[j];
                CHECK(total >= 0);
                return total;
            };
            CHECK(work({1, 0, 0, 0, 1, 0, 0, 0, 1}) == 3 * bulk * volume);
            CHECK(work({1, 0, 0, 0, -1, 0, 0, 0, 0}) == 2 * s * volume);
            CHECK(work({0, 1, 0, 1, 0, 0, 0, 0, 0}) == 2 * s * volume);
            CHECK(work({0, 1, 0, -1, 0, 0, 0, 0, 0}) == 0);
        };
        constexpr auto d = "1000000000000000000000000000000";
        check_rates(lambda, twice_mu);
        check_rates(lambda, f.r("3000000000000000000000000000001", d));
        check_rates(lambda, f.r("2999999999999999999999999999999", d));
        check_rates(f.r("2"), f.r("0"));
        check_rates(f.r("2"), f.r("1", d));
        check_rates(f.r("2"), f.r("-1", d));
        check_rates(f.r("0"), f.r("0"));
        // Project two separate homogeneous triangles (elasticity and
        // viscosity), admitting the original preparation budget for each.
        constexpr std::uint64_t interval_steps = std::uint64_t{2} * 5'000'000;
        const auto prepare = [&](const auto& l, std::uint64_t entry_limit,
                                 core::ResourcePlan& budget) {
            return coupling::detail::PgBeamRestShell::prepare(
                x.patch, x.attachment, x.endpoint, law, core::NumericalGeneration{1}, l,
                entry_limit, interval_steps, workspace, budget, &viscosity);
        };
        const auto& chart = x.attachment.chart();
        const auto id = take(chart.identity());
        auto stopped = limits;
        stopped.cancellation = requested_stop_token();
        core::ResourcePlan empty{0};
        const auto cancelled = prepare(stopped, 60000, empty);
        REQUIRE_FALSE(cancelled);
        CHECK(cancelled.error().code == core::FailureCode::Cancelled);
        const auto insufficient = prepare(limits, 60000, empty);
        REQUIRE_FALSE(insufficient);
        CHECK(insufficient.error().code == core::FailureCode::ResourceExceeded);
        const auto short_triangle = prepare(limits, 53627, plan);
        REQUIRE_FALSE(short_triangle);
        CHECK(short_triangle.error().code == core::FailureCode::ResourceExceeded);
        CHECK(id == take(chart.identity()));
        const auto before = plan.allocated_bytes();
        const auto result = prepare(limits, 60000, plan);
        CAPTURE(plan.allocated_bytes() - before);
        if (!result) {
            FAIL("PG beam preparation failure " << static_cast<int>(result.error().code) << " op "
                                                << static_cast<int>(result.error().operation));
            return;
        }
        const auto n = chart.free_columns().size();
        REQUIRE(n == 72);
        pg_mixed::M columns(data.reference.rows(), static_cast<Eigen::Index>(n));
        std::vector<PgCartesianExactPosition> direction(n);
        for (std::size_t first = 0; first < n; first += 3) {
            for (std::size_t axis = 0; axis < 3; ++axis)
                direction[first + axis][axis] = f.r("1");
            const auto lift = take(chart.tangent({id, direction}, limits, workspace, plan));
            REQUIRE(lift.size() == x.patch.reference_coordinates().size());
            for (std::size_t axis = 0; axis < 3; ++axis) {
                direction[first + axis][axis] = {};
                for (std::size_t i = 0; i < lift.size(); ++i)
                    columns(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(first + axis)) =
                        value(lift.values()[i][axis]);
            }
        }
        const double error = (data.trace * columns).norm() / columns.norm();
        CAPTURE(error);
        CHECK(error < 1e-12);
        const pg_mixed::PreparedChart prepared{{*result, id}, std::move(columns)};
        const auto rule = pg_mixed::prepare(data);
        pg_mixed::check_series(data, rule, &prepared);
        CHECK(id == take(chart.identity()));
    });
}

TEST_CASE("The resting viscosity kernel rejects directions and nonidentity placements",
          "[.beam-pg-prepare][SI-D05][V-PG][negative]") {
    using namespace pg_mixed_input;
    using namespace uvlas::structure::detail;
    Fixture f;
    core::ResourcePlan plan{partition_test::cap};
    const auto limits = query_limits();
    const auto moments = take(PgFlatMoments::prepare(limits, plan));
    const auto one = f.r("1"), shear = f.r("3");
    const PgFlatRestViscosity viscosity{one, shear};
    PgFlatVolumeGradient state{
        {},
        0,
        0,
        core::LayerId{1},
        PgFlatGradientKind::Direction,
        f.r("1"),
        take(plan.allocate<PgFlatGradientTerm>(1, core::Operation::LinearizeEquilibrium)),
        {}};
    const auto terms = state.terms.values();
    auto& tensor = terms.front().tensor;
    for (const auto i : {0U, 4U, 8U})
        tensor[i] = f.r("1");
    const auto attempt = [&] {
        return PgFlatTangentMoments::prepare_viscosity(moments, viscosity, state, limits, plan);
    };
    const auto direction = attempt();
    REQUIRE_FALSE(direction);
    CHECK(direction.error().code == core::FailureCode::InvalidInput);
    state.kind = PgFlatGradientKind::Placement;
    REQUIRE(attempt());
    tensor[1] = f.r("1", "1000000000000000000000000000000");
    const auto sheared = attempt();
    REQUIRE_FALSE(sheared);
    CHECK(sheared.error().code == core::FailureCode::Unsupported);
}
