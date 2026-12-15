#include "pg_flat_elastic_action.hpp"
#include "pg_trace_test_support.hpp"

namespace {
using namespace pg_trace_test;
using namespace uvlas::structure::detail;
using Point = std::array<Q, 3>;
struct RigidMotion {
    Point v, omega;
};
struct Inertia {
    Q volume, mass, twice_energy;
    Point momentum, angular;
};
Point cross(const Point& a, const Point& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Point point(const PgCartesianExactPosition& r) {
    return {q(r[0]), q(r[1]), q(r[2])};
}
ExactRational exact(Fixture& f, const Q& x) {
    return rat(f, numerator(x), denominator(x));
}

// Integrate the child's mass action on the actual conditioned volume coordinates.
void accumulate(Inertia& sum, const PgPreparedPatch& patch, Fixture& f, const RigidMotion& motion,
                core::ResourcePlan& plan) {
    auto limits = query_limits();
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    const auto bound = take(patch.conditioning().continuous_flat_bound(limits.algebra, plan));
    REQUIRE(q(bound) >= 0);
    REQUIRE(q(bound) < 1);
    const auto reference = patch.reference_coordinates();
    std::vector<PgCartesianExactPosition> velocity(reference.size());
    for (std::size_t i = 0; i < reference.size(); ++i) {
        const auto rotation = cross(motion.omega, point(reference[i]));
        for (std::size_t j = 0; j < 3; ++j)
            velocity[i][j] = exact(f, q(patch.translation()[i]) * motion.v[j] + rotation[j]);
    }
    const auto identity = take(patch.info()).identity;
    const auto field =
        take(PgFlatPlacement::prepare_direction(patch, {identity, velocity}, limits, plan));
    const auto& source = partition(patch);
    const auto volumes = take(source.volumes());
    const auto layers = take(source.layers());
    const auto density = f.r("2");
    const auto moments = take(PgFlatMoments::prepare(limits, plan));
    PgFlatMassScratch scratch{plan};
    for (std::size_t k = 0; k < volumes.size(); ++k) {
        const auto layer = layers[static_cast<std::size_t>(volumes[k].layer)].id;
        const auto mass = take(field.mass_volume(patch, static_cast<core::Index>(k), layer, density,
                                                 moments, limits, scratch));
        REQUIRE(mass.patch == identity);
        REQUIRE(mass.mass_kg.sign() > 0);
        REQUIRE(mass.action_kg_metres.size() == reference.size());
        sum.mass += q(mass.mass_kg);
        sum.volume += q(mass.mass_kg) / q(density);
        for (std::size_t i = 0; i < reference.size(); ++i) {
            const auto impulse = point(mass.action_kg_metres.values()[i]);
            const auto torque = cross(point(reference[i]), impulse);
            for (std::size_t j = 0; j < 3; ++j) {
                sum.momentum[j] += q(patch.translation()[i]) * impulse[j];
                sum.angular[j] += torque[j];
                sum.twice_energy += q(velocity[i][j]) * impulse[j];
            }
        }
    }
    CHECK(take(patch.info()).identity == identity);
}

void child(Inertia& sum, const Q& length, const Q& thickness, const Q& x, const Q& z, bool rib,
           const RigidMotion& motion) {
    Fixture f;
    const auto zero = f.r("0"), width = exact(f, 5 * length), scale = f.r("1", "5");
    const ExactChartPolynomial flat;
    f.graph = take(PgGraph::prepare({zero, width, zero, flat, 1, PgGraphConvention::Version1},
                                    {exact_limits(), 64, {}}, f.input_plan));
    for (auto& h : f.heights)
        h = exact(f, thickness);
    std::array<ExactRational, 9> rotation{};
    rotation[4] = f.r("1");
    if (rib) {
        rotation[6] = f.r("1");
        rotation[2] = f.r("-1");
    } else {
        rotation[0] = f.r("1");
        rotation[8] = f.r("1");
    }
    const PgCartesianExactPosition origin{exact(f, x), {}, exact(f, z)};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    const auto panel = patch(f, {rotation, origin, scale}, workspace, plan);
    accumulate(sum, panel, f, motion, plan);
}

// Two complete axis-aligned boxes, independent of patch coordinates and ordering.
void box(Inertia& value, const Point& centre, const Point& sides, const RigidMotion& motion) {
    const Q volume = sides[0] * sides[1] * sides[2], mass = 2 * volume;
    value.volume += volume;
    value.mass += mass;
    Point momentum{};
    for (std::size_t j = 0; j < 3; ++j) {
        const auto a = (j + 1) % 3, b = (j + 2) % 3;
        const Q velocity = motion.v[j] + motion.omega[a] * centre[b] - motion.omega[b] * centre[a];
        const Q inertia = mass * (sides[a] * sides[a] + sides[b] * sides[b]) / 12;
        momentum[j] = mass * velocity;
        value.momentum[j] += momentum[j];
        value.angular[j] += inertia * motion.omega[j];
        value.twice_energy +=
            mass * velocity * velocity + inertia * motion.omega[j] * motion.omega[j];
    }
    for (std::size_t j = 0; j < 3; ++j) {
        const auto a = (j + 1) % 3, b = (j + 2) % 3;
        value.angular[j] += centre[a] * momentum[b] - centre[b] * momentum[a];
    }
}
TEST_CASE("Fold footprint and thickness partitions preserve shell mass and rigid inertia",
          "[V-JOINT][V-PG][CN-D07][CN-D08][verification]") {
    const RigidMotion motion{{Q{3} / 10, -Q{1} / 5, Q{7} / 10}, {Q{2} / 5, Q{4} / 5, -Q{1} / 10}};
    for (const unsigned denominator : {10U, 20U}) {
        const Q h = Q{1} / denominator;
        Inertia reference{};
        box(reference, {Q{1} / 2, Q{1} / 10, 0}, {1, Q{1} / 5, h}, motion);
        box(reference, {1 - h / 2, Q{1} / 10, h / 2 + Q{1} / 4}, {h, Q{1} / 5, Q{1} / 2}, motion);
        for (const unsigned divisions : {1U, 2U, 4U}) {
            CAPTURE(h, divisions);
            Inertia actual{};
            const Q depth = h / divisions;
            for (unsigned i = 0; i < divisions; ++i) {
                CAPTURE(i);
                const Q offset = depth * (2 * i + 1) / 2;
                const Q z = offset - h / 2;
                child(actual, 1 - h, depth, 0, z, false, motion);
                child(actual, h, depth, 1 - h, z, false, motion);
                child(actual, Q{1} / 2, depth, 1 - h + offset, h / 2, true, motion);
            }
            CHECK(actual.volume == reference.volume);
            CHECK(actual.mass == reference.mass);
            CHECK(actual.twice_energy == reference.twice_energy);
            for (std::size_t j = 0; j < 3; ++j) {
                CHECK(actual.momentum[j] == reference.momentum[j]);
                CHECK(actual.angular[j] == reference.angular[j]);
            }
        }
    }
}
} // namespace
