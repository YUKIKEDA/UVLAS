#include "pg_beam_mixed_input.hpp"

#include <Eigen/Geometry>
namespace {
using namespace pg_mixed_input;
std::array<ExactRational, 9> rational_rotation(Fixture& f, const pg_mixed::Rotation& r) {
    const Eigen::Quaterniond quaternion(r);
    const auto w = independent_double(quaternion.w());
    const std::array<Q, 3> v{independent_double(quaternion.x()), independent_double(quaternion.y()),
                             independent_double(quaternion.z())};
    const Q norm = w * w + v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    std::array<ExactRational, 9> result;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            Q entry = 2 * v[i] * v[j];
            if (i == j)
                entry += 2 * w * w - norm;
            else
                entry += ((i + 1) % 3 == j ? -2 : 2) * w * v[3 - i - j];
            entry /= norm;
            result[3 * i + j] = rat(f, numerator(entry), denominator(entry));
            REQUIRE(std::abs(value(result[3 * i + j]) - r(static_cast<Eigen::Index>(i),
                                                          static_cast<Eigen::Index>(j))) < 1e-13);
        }
    return result;
}
void original_rows(Fixture& f, const uvlas::structure::detail::PgBeamAxialInput& x,
                   const Selection& selection, const pg_mixed::Result& result, double scale,
                   const PgReferenceLimits& limits, core::ResourcePlan& plan) {
    const auto& state = result.state;
    const auto rotation = rational_rotation(f, state.rotation);
    const auto binary = [&](double a) {
        return take(ExactRational::from_binary64(a, limits.algebra, plan));
    };
    Vector p{}, zero{};
    for (std::size_t i = 0; i < 3; ++i)
        p[i] = binary(state.p[static_cast<Eigen::Index>(i)]);
    const auto reference = x.patch.reference_coordinates();
    std::vector<Vector> coordinates(reference.size()), zero_direction(reference.size()),
        multipliers(x.attachment.rows().size());
    for (std::size_t i = 0; i < reference.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const Q a = q(reference[i][j]) +
                        independent_double(state.displacements(static_cast<Eigen::Index>(i),
                                                               static_cast<Eigen::Index>(j)));
            coordinates[i][j] = rat(f, numerator(a), denominator(a));
        }
    for (std::size_t i = 0; i < selection.rows.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const auto component =
                state.multipliers(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
            multipliers[static_cast<std::size_t>(selection.rows[i])][j] =
                binary(component / selection.lengths[i]);
        }
    using namespace uvlas::structure::detail;
    const BeamReferenceFrame tip{rotation, p};
    const auto action = take(
        evaluate_pg_beam_trace(x.attachment,
                               {take(x.attachment.chart().identity()), coordinates, zero_direction,
                                multipliers, x.endpoint, tip, x.endpoint, tip, zero, zero},
                               limits, plan));
    double gap = 0;
    for (const auto& row : action.gap.values())
        for (const auto& y : row)
            gap = std::max(gap, std::abs(value(y)));
    const auto& ref = result.reaction;
    pg_mixed::V error = ref;
    for (std::size_t j = 0; j < 3; ++j) {
        error[static_cast<Eigen::Index>(j)] -= value(action.world_force[j]);
        error[static_cast<Eigen::Index>(j + 3)] -= value(action.local_moment[j]);
        for (std::size_t i = 0; i < reference.size(); ++i)
            error[static_cast<Eigen::Index>(6 + 3 * i + j)] -=
                value(action.shell_force.values()[i][j]);
    }
    const double relative = error.norm() / ref.norm();
    const double original = (result.imbalance - error).norm() / scale;
    double geometric = 0;
    for (Eigen::Index i = 0; i < 3; ++i)
        for (Eigen::Index j = 0; j < 3; ++j)
            geometric = std::max(
                geometric, std::abs(value(action.geometric[static_cast<std::size_t>(3 * i + j)]) -
                                    result.geometric(i, j)));
    CAPTURE(gap, relative, original, geometric);
    // Direct component comparison at the small-system tolerance (numeric-tests.mdc).
    CHECK(geometric < 1e-12);
    CHECK(original < 1e-8);
    CHECK(gap < 1e-9);
    CHECK(relative < 1e-8);
}
} // namespace
TEST_CASE("Mixed shell loads reach the same beam attachment by KKT and elimination",
          "[V-JOINT][V-PG][CN-D02][CN-D03][CN-D04][SH-D05][BM-D01][verification]") {
    with_model([](Fixture& f, const uvlas::structure::detail::PgBeamAxialInput& x,
                  const uvlas::structure::detail::PgBeamAxialSolution& axial,
                  const pg_mixed::Model& data, const Selection& selection,
                  const PgReferenceLimits& limits, core::ResourcePlan& plan) {
        const auto n = data.reference.rows();
        const auto pivots = x.attachment.chart().pivots();
        const auto rule = pg_mixed::prepare(data);
        for (const pg_mixed::Triple& load :
             {pg_mixed::Triple{1, 0, 0}, pg_mixed::Triple{1, .004, -.003}}) {
            const auto kkt = pg_mixed::solve(data, rule, load, false);
            const auto reduced = pg_mixed::solve(data, rule, load, true);
            const auto& a = kkt.state;
            const auto& b = reduced.state;
            const double state = std::max(
                {(a.p - b.p).cwiseAbs().maxCoeff(), (a.rotation - b.rotation).cwiseAbs().maxCoeff(),
                 (a.displacements - b.displacements).cwiseAbs().maxCoeff()});
            const double dual =
                (kkt.reaction - reduced.reaction).norm() / (load.norm() * data.face.norm());
            CAPTURE(load[1], n, pivots.size(), kkt.residual, reduced.residual, kkt.gap, reduced.gap,
                    kkt.updates, reduced.updates, state, dual);
            CHECK(state < 1e-8);
            CHECK(dual < 1e-8);
            CHECK(kkt.residual < 1e-8);
            CHECK(reduced.residual < 1e-8);
            CHECK(kkt.gap < 1e-9);
            CHECK(reduced.gap < 1e-9);
            for (const auto* result : {&kkt, &reduced}) {
                const auto& solved = result->state;
                const pg_mixed::Triple centre =
                    (data.reference + solved.displacements).transpose() * data.face;
                const pg_mixed::Triple moment =
                    solved.rotation.transpose() * (centre - solved.p).cross(load);
                const double force_error = (result->reaction.head<3>() + load).norm();
                const double moment_error = (result->reaction.segment<3>(3) + moment).norm();
                CAPTURE(force_error, moment_error);
                CHECK(force_error < 1e-8);
                CHECK(moment_error < 1e-8);
                original_rows(f, x, selection, *result, load.norm() * data.face.norm(), limits,
                              plan);
            }
            if (load[1] == 0) {
                const double displacement = data.face.dot(a.displacements.col(0));
                CHECK(std::abs(displacement / value(axial.loaded_face_displacement) - 1) < 1e-8);
            }
        }
    });
}
