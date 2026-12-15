#include "coupling/pg_beam_rest_shell.hpp"
#include "pg_beam_mixed_input.hpp"
#include "pg_beam_modal.hpp"
#include "pg_flat_elastic_action.hpp"

#include <numbers>

namespace {
using namespace pg_mixed_input;
// The terminal element's original six rows are independent of the plate
// reduction. Integrate the quadratic centreline shape against each test
// function with a three-point Gauss rule.
std::array<double, 6> tip_rows(const std::array<double, 12>& y, double lambda, double length) {
    constexpr double area = .05;
    constexpr double inertia = area * area / (4 * std::numbers::pi);
    std::array<double, 6> force{};
    for (std::size_t j = 0; j < 3; ++j) {
        const double sign = j == 1 ? 1. : -1.;
        const auto turn = j == 0 ? 3 : 6 - j;
        const double arm = j == 0 ? 0. : sign * length / 2;
        const double strain = (y[j + 6] - y[j] - arm * (y[turn] + y[turn + 6])) / length;
        force[j] = (j == 0 ? 1000 * area : 500 * area * 5 / 6) * strain;
        force[turn] = 1000 * inertia * (y[turn + 6] - y[turn]) / length - arm * force[j];
        for (const auto k : {-1, 0, 1}) {
            const auto point = (1 + k * std::sqrt(.6)) / 2;
            const auto weight = (k == 0 ? 8. : 5.) / 18;
            const auto lever = arm * point * (1 - point);
            const auto u = (1 - point) * y[j] + point * y[j + 6] + lever * (y[turn] - y[turn + 6]);
            const auto angle = (1 - point) * y[turn] + point * y[turn + 6];
            const auto factor = 2 * lambda * length * weight;
            force[j] -= factor * area * point * u;
            force[turn] -= factor * ((j == 0 ? 2 : 1) * inertia * point * angle - area * lever * u);
        }
    }
    return force;
}
void check_columns(const coupling::detail::PgBeamRestShell& owner,
                   const structure::detail::PgBeamAxialInput& x,
                   coupling::detail::PgBeamRestSpectrum& modes, std::size_t count,
                   const PgReferenceLimits& limits, core::Workspace& workspace,
                   core::ResourcePlan& plan) {
    const auto& basis = std::get<numerics::TwoWord<double>>(modes.basis.storage());
    const auto& eigenvalues = std::get<numerics::TwoWord<double>>(modes.eigenvalues.storage());
    const auto read = [](const auto& pair, std::size_t i) -> Q {
        return Q(pair.hi.values()[i]) + Q(pair.lo.values()[i]);
    };
    const auto n = modes.free_coordinates.size();
    const auto generation = modes.basis.generation();
    const auto run = [&](std::size_t index, auto endpoint, auto version) {
        return owner.recover_mode(x.patch, x.attachment, modes, endpoint, version, index, limits,
                                  workspace, plan);
    };
    // Keep the same matrix generation and chart. A different prepared
    // attachment must not supply the native shell operators.
    const auto saved = modes.shell_identity;
    if (!saved) {
        FAIL("Missing shell identity");
        return;
    }
    auto altered = *saved;
    altered.bytes[0] ^= std::byte{1};
    modes.shell_identity = altered;
    const auto mixed = run(0, modes.endpoint, generation);
    modes.shell_identity = saved;
    REQUIRE_FALSE(mixed);
    CHECK(mixed.error().code == core::FailureCode::StaleGeneration);
    auto old = modes.endpoint;
    ++old.revision;
    const auto stale = run(0, old, generation);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    const auto changed = run(0, modes.endpoint, core::NumericalGeneration{51});
    REQUIRE_FALSE(changed);
    CHECK(changed.error().code == core::FailureCode::StaleGeneration);
    const auto outside = run(n, modes.endpoint, generation);
    REQUIRE_FALSE(outside);
    CHECK(outside.error().code == core::FailureCode::InvalidInput);
    for (const auto index : {0U, 6U}) {
        CAPTURE(index, count);
        const auto before = plan.allocated_bytes();
        const auto result = take(run(index, modes.endpoint, generation));
        CAPTURE(plan.allocated_bytes() - before);
        const auto lambda = read(eigenvalues, index);
        const auto first = index * n + 6 * count;
        const auto& chart = x.attachment.chart();
        std::array<double, 12> end{};
        for (std::size_t j = 0; j < 12; ++j)
            end[j] = read(basis, first - 12 + j).convert_to<double>();
        const auto reference =
            tip_rows(end, lambda.convert_to<double>(), 1. / static_cast<double>(count));
        double force_error = 0, moment_error = 0;
        for (std::size_t j = 0; j < 3; ++j) {
            force_error =
                std::max(force_error, std::abs(value(result.world_force[j]) - reference[j]));
            moment_error =
                std::max(moment_error, std::abs(value(result.local_moment[j]) - reference[3 + j]));
        }
        double residual = 0;
        bool low = false;
        for (std::size_t i = 0; i < chart.free_columns().size(); ++i) {
            const auto k = static_cast<std::size_t>(chart.free_columns()[i]);
            for (std::size_t j = 0; j < 3; ++j) {
                const auto p = (j + 1) % 3, r = (j + 2) % 3;
                const auto arm = [&](std::size_t d) -> Q {
                    return q(x.patch.reference_coordinates()[k][d]) -
                           q(x.patch.translation()[k]) * q(x.endpoint.origin_metres[d]);
                };
                const auto source = first + 3 * i + j;
                const auto u =
                    read(basis, source) + q(x.patch.translation()[k]) * read(basis, first - 6 + j) +
                    read(basis, first - 3 + p) * arm(r) - read(basis, first - 3 + r) * arm(p);
                low = low || basis.lo.values()[source] != 0;
                CHECK(q(result.displacement.values()[k][j]) == u);
                residual = std::max(residual, std::abs(value(result.free_residual.values()[i][j])));
            }
        }
        CHECK(low);
        for (std::size_t i = 0; i < result.acceleration.size(); ++i)
            for (std::size_t j = 0; j < 3; ++j) {
                CHECK(result.velocity.values()[i][j].sign() == 0);
                CHECK(q(result.acceleration.values()[i][j]) ==
                      -lambda * q(result.displacement.values()[i][j]));
            }
        CAPTURE(force_error, moment_error, residual);
        CHECK(force_error < 1e-10);
        CHECK(moment_error < 1e-10);
        CHECK(residual < 1e-10);
    }
}

void check_recovery(const coupling::detail::PgBeamRestShell& owner, Fixture& f,
                    const structure::detail::PgBeamAxialInput& x, const pg_mixed::Rule& rule,
                    const PgReferenceLimits& limits, core::Workspace& workspace,
                    core::ResourcePlan& plan) {
    using namespace coupling::detail;
    using pg_mixed::M;
    const auto& chart = x.attachment.chart();
    const auto id = take(chart.identity());
    const auto n = x.patch.reference_coordinates().size(), m = chart.free_columns().size();
    std::vector<Vector> u(m), v(m), a(m), load(n);
    PgBeamRestState state{id, core::NumericalGeneration{1}, {{}, u}, {{}, v}, {{}, a}, load};
    const auto compute = [&](const auto& budget, core::ResourcePlan& memory) {
        return owner.recover(x.patch, x.attachment, state, budget, workspace, memory);
    };
    auto stopped = limits;
    stopped.cancellation = requested_stop_token();
    core::ResourcePlan empty{0};
    const auto reject = [&](auto result, core::FailureCode code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
    };
    reject(compute(stopped, empty), core::FailureCode::Cancelled);
    reject(compute(limits, empty), core::FailureCode::ResourceExceeded);
    state.generation = core::NumericalGeneration{2};
    reject(compute(limits, plan), core::FailureCode::StaleGeneration);
    state.generation = core::NumericalGeneration{1};
    state.chart.bytes[0] ^= std::byte{1};
    reject(compute(limits, plan), core::FailureCode::StaleGeneration);
    state.chart = id;
    state.velocity.free = state.velocity.free.first(m - 1);
    reject(compute(limits, plan), core::FailureCode::InvalidInput);
    state.velocity.free = v;
    // Load an original trace row, offset from the joint. Its transpose
    // on the plate is balanced without any deformation.
    const auto rows = x.attachment.rows();
    std::size_t row = 0;
    while (row < rows.size() &&
           (rows[row].translation.sign() == 0 || rows[row].reference_position[1].sign() == 0))
        ++row;
    REQUIRE(row < rows.size());
    for (const auto& t : take(chart.original().row(static_cast<core::Index>(row))))
        load[static_cast<std::size_t>(t.column)][2] =
            take(t.coefficient.clone(limits.algebra, plan));
    state.velocity.endpoint[2] = f.r("2");
    state.velocity.endpoint[3] = f.r("1");
    const auto balanced = take(compute(limits, plan));
    const auto b = q(rows[row].translation), y = q(rows[row].reference_position[1]);
    CHECK(q(balanced.world_force[2]) == b);
    CHECK(q(balanced.local_moment[0]) == y);
    CHECK(q(balanced.endpoint_power) == 2 * b + y);
    CHECK(q(balanced.endpoint_power) != 0);
    CHECK(q(balanced.endpoint_power) == -q(balanced.shell_power));
    for (const auto& t : balanced.free_residual.values())
        for (const auto& e : t)
            CHECK(e.sign() == 0);
    for (std::size_t j = 0; j < 6; ++j)
        CHECK(q(balanced.endpoint_residual[j]) ==
              -q((j < 3 ? balanced.world_force : balanced.local_moment)[j % 3]));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            CHECK(q(balanced.shell_force.values()[i][j]) == -q(load[i][j]));
    // General motion away from balance, with all three operators active.
    const auto fill = [&](auto& variation, auto& free, unsigned seed) {
        const auto sample = [&](std::size_t k) {
            return f.r(std::to_string(static_cast<int>((seed * (k + 1)) % 17) - 8), "1024");
        };
        for (std::size_t k = 0; k < 6; ++k)
            variation.endpoint[k] = sample(k);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                free[i][k] = sample(6 + 3 * i + k);
    };
    fill(state.displacement, u, 3);
    fill(state.velocity, v, 7);
    fill(state.acceleration, a, 11);
    const auto before = plan.allocated_bytes();
    const auto result = take(compute(limits, plan));
    CAPTURE(plan.allocated_bytes() - before);
    const auto check = [&](const auto& field, const auto& variation) {
        REQUIRE(field.size() == n);
        const auto& e = variation.endpoint;
        for (std::size_t i = 0; i < m; ++i) {
            const auto k = static_cast<std::size_t>(chart.free_columns()[i]);
            for (std::size_t j = 0; j < 3; ++j) {
                const auto p = (j + 1) % 3, r = (j + 2) % 3;
                const auto arm = [&](std::size_t d) -> Q {
                    return q(x.patch.reference_coordinates()[k][d]) -
                           q(x.patch.translation()[k]) * q(x.endpoint.origin_metres[d]);
                };
                CHECK(q(field.values()[k][j]) == q(variation.free[i][j]) +
                                                     q(x.patch.translation()[k]) * q(e[j]) +
                                                     q(e[3 + p]) * arm(r) - q(e[3 + r]) * arm(p));
            }
        }
        for (std::size_t k = 0; k < rows.size(); ++k) {
            const auto terms = take(chart.original().row(static_cast<core::Index>(k)));
            for (std::size_t j = 0; j < 3; ++j) {
                const auto p = (j + 1) % 3, r = (j + 2) % 3;
                const auto arm = [&](std::size_t d) -> Q {
                    return q(rows[k].reference_position[d]) -
                           q(rows[k].translation) * q(x.endpoint.origin_metres[d]);
                };
                Q sum{};
                for (const auto& term : terms)
                    sum += q(term.coefficient) *
                           q(field.values()[static_cast<std::size_t>(term.column)][j]);
                CHECK(sum == q(rows[k].translation) * q(e[j]) + q(e[3 + p]) * arm(r) -
                                 q(e[3 + r]) * arm(p));
            }
        }
    };
    check(result.displacement, state.displacement);
    check(result.velocity, state.velocity);
    check(result.acceleration, state.acceleration);
    const auto matrix = [&](std::span<const Vector> field) {
        M data(static_cast<Eigen::Index>(n), 3);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                data(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) =
                    value(field[i][j]);
        return data;
    };
    const M du = rule.gradients * matrix(result.displacement.values()),
            dv = rule.gradients * matrix(result.velocity.values());
    M stress(du.rows(), 3);
    for (Eigen::Index k = 0; k < rule.weights.size(); ++k) {
        const pg_mixed::Rotation d = du.middleRows<3>(3 * k), rate = dv.middleRows<3>(3 * k);
        stress.middleRows<3>(3 * k) =
            rule.weights[k] * (500 * (d + d.transpose()) + 1.5 * (rate + rate.transpose()) -
                               rate.trace() * pg_mixed::Rotation::Identity());
    }
    const M inertia = rule.values.transpose() * (2 * rule.weights).asDiagonal() *
                      (rule.values * matrix(result.acceleration.values()));
    const M target = rule.gradients.transpose() * stress + inertia - matrix(load);
    const double difference = (matrix(result.residual.values()) - target).norm() / target.norm();
    CAPTURE(difference);
    CHECK(difference < 1e-12);
    std::vector<std::array<Q, 3>> expected(n);
    for (std::size_t k = 0; k < m; ++k)
        for (std::size_t j = 0; j < 3; ++j)
            expected[static_cast<std::size_t>(chart.free_columns()[k])][j] =
                q(result.free_residual.values()[k][j]);
    std::array<Q, 6> action{};
    Q power{};
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const auto p = (j + 1) % 3, r = (j + 2) % 3;
            const auto arm = [&](std::size_t d) -> Q {
                return q(x.patch.reference_coordinates()[i][d]) -
                       q(x.patch.translation()[i]) * q(x.endpoint.origin_metres[d]);
            };
            const auto force = q(result.shell_force.values()[i][j]);
            const auto residual = q(result.residual.values()[i][j]);
            CHECK(residual == expected[i][j] + force);
            power += force * q(result.velocity.values()[i][j]);
            action[j] += q(x.patch.translation()[i]) * residual;
            action[p + 3] += arm(r) * residual;
            action[r + 3] -= arm(p) * residual;
        }
    CHECK(power == q(result.shell_power));
    CHECK(power == -q(result.endpoint_power));
    for (std::size_t j = 0; j < 6; ++j)
        CHECK(q(result.endpoint_residual[j]) == action[j]);
    CHECK(action[0] != -q(result.world_force[0]));
}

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
    PgFlatMassScratch scratch{plan};
    Q total{};
    for (std::size_t j = 0; j < volumes.size(); ++j) {
        const auto index = static_cast<core::Index>(j);
        const auto layer = layers[static_cast<std::size_t>(volumes[j].layer)].id;
        const auto mass =
            take(direction.mass_volume(patch, index, layer, density, moments, limits, scratch));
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
        const pg_mixed::PreparedChart prepared{{*result, id,
                                                [&](auto& modes, std::size_t count) {
                                                    check_columns(*result, x, modes, count, limits,
                                                                  workspace, plan);
                                                }},
                                               std::move(columns)};
        const auto rule = pg_mixed::prepare(data);
        check_recovery(*result, f, x, rule, limits, workspace, plan);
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
