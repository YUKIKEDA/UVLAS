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

PgPreparedPatch panel_at(const Q& length, const Q& thickness, const Q& x, const Q& z, bool rib,
                         core::Workspace& workspace, core::ResourcePlan& plan) {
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
    return patch(f, {rotation, origin, scale}, workspace, plan);
}
void child(Inertia& sum, const Q& length, const Q& thickness, const Q& x, const Q& z, bool rib,
           const RigidMotion& motion) {
    Fixture f;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    const auto panel = panel_at(length, thickness, x, z, rib, workspace, plan);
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
using Triple = PgCartesianExactPosition;
std::vector<Triple> field_coefficients(Fixture& f, std::size_t n, std::size_t seed) {
    std::vector<Triple> result(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            result[i][j] =
                f.r(std::to_string(static_cast<int>((7 * i + 3 * j + seed) % 19) - 9), "13");
    return result;
}
Q monomial(const Q& term, unsigned degree) {
    Q value{1};
    for (unsigned i = 0; i < degree; ++i)
        value *= term;
    return value;
}
PgConditionedReferenceBatch sample(Fixture& f, const PgPreparedPatch& panel, bool below,
                                   const PgReferenceLimits& limits, core::ResourcePlan& plan) {
    const auto& domain = partition(panel);
    const auto faces = take(domain.horizontal_faces());
    const auto layers = take(domain.layers());
    std::vector<PgReferencePoint> query;
    const auto u = f.r("1", "5"), v = f.r("2", "7");
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const auto& face = faces[i];
        const auto& layer = layers[static_cast<std::size_t>(face.layer)];
        if (below ? face.side == PgPartitionFaceSide::Upper && q(layer.upper) == 1
                  : face.side == PgPartitionFaceSide::Lower && q(layer.lower) == -1)
            query.emplace_back(PgReferenceHorizontalPoint{static_cast<core::Index>(i), u, v});
    }
    return take(panel.evaluate_reference(query, limits, plan));
}

void check_layer_pair(const Q& h, bool rib) {
    CAPTURE(h, rib);
    Fixture f;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    auto limits = query_limits();
    limits.maximum_scalar_operations = 300000000;
    limits.maximum_partition_visits = 100000000;
    limits.algebra.maximum_value_bits = 65536;
    limits.algebra.maximum_work_bits = 262144;
    const Q length = rib ? Q{1} / 2 : h;
    const Q thin = h / 4, thick = h - thin;
    const auto at = [&](const Q& depth, const Q& height) {
        return panel_at(length, height, rib ? 1 - h / 2 - depth : Q(1 - h), rib ? Q(h / 2) : depth,
                        rib, workspace, plan);
    };
    const auto a = at(-thick / 2, thin), b = at(thin / 2, thick);
    const auto id_a = take(a.info()).identity, id_b = take(b.info()).identity;
    const PgTraceLimits budget{limits, 100000};
    const auto reject = [&](const auto& x, const auto& y, const auto& policy, auto bytes) {
        core::ResourcePlan memory{bytes};
        const auto result = PgFullTrace::prepare_flat_layers(x, y, policy, workspace, memory);
        REQUIRE_FALSE(result);
        return result.error().code;
    };
    CHECK(reject(b, a, budget, profile) == core::FailureCode::GeometryInvalid);
    CHECK(reject(a, a, budget, profile) == core::FailureCode::GeometryInvalid);
    CHECK(reject(a, b, budget, 0U) == core::FailureCode::ResourceExceeded);
    CHECK(reject(a, b, PgTraceLimits{limits, 0}, profile) == core::FailureCode::ResourceExceeded);
    auto cancelled = budget;
    cancelled.arithmetic.cancellation = requested_stop_token();
    CHECK(reject(a, b, cancelled, profile) == core::FailureCode::Cancelled);
    const auto trace = take(PgFullTrace::prepare_flat_layers(a, b, budget, workspace, plan));
    REQUIRE(trace.overlaps().size() == 4);
    for (const auto& span : trace.overlaps()) {
        CHECK(span.left_edge == -1);
        CHECK(span.right_edge == -1);
        CHECK(q(span.left_depth.lower_first) == thin / 2);
        CHECK(q(span.right_depth.upper_first) == -thick / 2);
    }
    const auto ref =
        take(trace.residual({id_a, id_b, a.reference_coordinates(), b.reference_coordinates()},
                            limits, workspace, plan));
    for (const auto& t : ref.values())
        for (const auto& d : t)
            REQUIRE(d.sign() == 0);
    const auto x = field_coefficients(f, a.reference_coordinates().size(), 0);
    const auto y = field_coefficients(f, b.reference_coordinates().size(), 5);
    const auto stale = trace.apply({id_b, id_a, x, y}, limits, workspace, plan);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    const auto applied = take(trace.apply({id_a, id_b, x, y}, limits, workspace, plan));
    const auto lower = sample(f, a, true, limits, plan), upper = sample(f, b, false, limits, plan);
    REQUIRE(lower.points.size() == 8);
    REQUIRE(lower.points.size() == upper.points.size());
    const auto rows = trace.original_rows();
    std::vector<Point> weights(rows.size()), expected(x.size() + y.size());
    const auto forces = field_coefficients(f, lower.points.size(), 11);
    Q virtual_work{};
    bool non_affine = false;
    for (std::size_t k = 0; k < lower.points.size(); ++k) {
        const auto& p = lower.points.values()[k];
        const auto& other = upper.points.values()[k];
        REQUIRE(q(p.g) == 1);
        REQUIRE(q(other.g) == 1);
        const auto coordinate = [](const PgReferenceScalar& scalar) -> Q {
            return q(scalar.rational) + q(scalar.radical);
        };
        for (std::size_t j = 0; j < 3; ++j)
            CHECK(coordinate(p.position_metres[j]) == coordinate(other.position_metres[j]));
        if (rib)
            CHECK(coordinate(p.position_metres[0]) == 1 - h / 4);
        else
            CHECK(coordinate(p.position_metres[2]) == -h / 4);
        const Q s = q(p.s), t = q(p.t), u = 4 * s - (s > Q{1} / 2 ? 3 : 1),
                v = 4 * t - (t > Q{1} / 2 ? 3 : 1);
        Point jump{}, polynomial{};
        const auto impulse = point(forces[k]);
        const auto add = [&](const PgConditionedReferenceBatch& values, const auto& states,
                             std::size_t offset, int sign) {
            for (std::size_t i = 0; i < states.size(); ++i) {
                const auto& shape = values.columns.values()[k * states.size() + i].value;
                const Q factor = sign * (q(shape.rational) + q(shape.radical));
                for (std::size_t j = 0; j < 3; ++j) {
                    jump[j] += factor * q(states[i][j]);
                    expected[offset + i][j] += factor * impulse[j];
                }
            }
        };
        add(lower, x, 0, 1);
        add(upper, y, x.size(), -1);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& row = rows[i];
            const auto& span = trace.overlaps()[static_cast<std::size_t>(row.overlap)];
            if (s <= q(span.active_first) || s >= q(span.active_last) || t <= q(span.first) ||
                t >= q(span.last))
                continue;
            const auto a_power = row.power / 32, b_power = row.power % 32;
            const Q factor = monomial(u, a_power) * monomial(v, b_power);
            for (std::size_t j = 0; j < 3; ++j) {
                const auto& term = applied.values()[i][j];
                non_affine = non_affine || (term.sign() != 0 && a_power + b_power >= 2);
                polynomial[j] += factor * q(term);
                weights[i][j] += factor * impulse[j];
            }
        }
        for (std::size_t j = 0; j < 3; ++j) {
            CHECK(jump[j] == polynomial[j]);
            virtual_work += jump[j] * impulse[j];
        }
    }
    REQUIRE(non_affine);
    std::vector<Triple> dual(weights.size());
    for (std::size_t i = 0; i < weights.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j)
            dual[i][j] = exact(f, weights[i][j]);
    const auto action = take(trace.transpose(dual, limits, workspace, plan));
    REQUIRE(action.size() == expected.size());
    Q work{};
    for (std::size_t i = 0; i < action.size(); ++i) {
        const auto& state = i < x.size() ? x[i] : y[i - x.size()];
        for (std::size_t j = 0; j < 3; ++j) {
            const Q force = q(action.values()[i][j]);
            CHECK(force == expected[i][j]);
            work += q(state[j]) * force;
        }
    }
    CHECK(work == virtual_work);
    CHECK(work != 0);
    CHECK(id_a == take(a.info()).identity);
    CHECK(id_b == take(b.info()).identity);
}
TEST_CASE("Adjacent PG child surfaces transfer non-affine traces and original forces",
          "[V-JOINT][V-PG][CN-D01][CN-D03][CN-D08][CN-D09][verification][negative]") {
    for (const unsigned d : {10U, 20U})
        for (const bool rib : {false, true})
            check_layer_pair(Q{1} / d, rib);
}
} // namespace
