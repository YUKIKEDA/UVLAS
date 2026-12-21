#include "io/test_traction_probes.hpp"

#include "structure/pg_dynamics.hpp"

#include <catch2/catch_test_macros.hpp>
namespace uvlas::io::traction_test {
namespace {
using namespace structure;
using namespace structure::shell;
using Q = Rational;

// Independent reference prism. World X is thickness, Y is the load axis.
// Only its length changes. Material density refers to the undeformed volume.
struct Prism {
    const Q h{254, 100000}, length{2}, width{2}, rho{7850}, young{200000000000LL};
    const Q stretch{1025, 1024};
    const Q mass = rho * length * width * h;
    const Q green = (stretch * stretch - 1) / 2;
    const Q second = young * green;
};
void near(const Q& x, const Q& ref) {
    REQUIRE(abs(x - ref) <= (1 + abs(ref)) / 1000000000000LL);
}
void near(const Scalar& x, const Q& ref) {
    const Scalar expected = ref.convert_to<Scalar>();
    REQUIRE(abs(x - expected) <= (1 + abs(expected)) / 1000000000000LL);
}

PgValues world_positions(const TractionPlate& plate, const PgValues& local) {
    const auto t = plate.local.translation();
    REQUIRE(t.size() == local.size());
    PgValues world(local.size());
    for (std::size_t i = 0; i < t.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            world[i][j] = plate.world.origin[j] * t[i];
            for (unsigned k = 0; k < 3; ++k)
                world[i][j] += plate.world.rotation[j][k] * local[i][k];
        }
    return world;
}

void mass_properties(const TractionPlate& plate, const PgValues& xyz, const Prism& prism,
                     const Q& stretch, PgTraceLimits limits) {
    const auto trial = plate.local.trial();
    const auto& rho = plate.local.input().data().density;
    const auto t = plate.local.translation();
    PgValues unit(t.size());
    for (std::size_t i = 0; i < t.size(); ++i)
        unit[i].fill(t[i]);
    auto apply = [&](const PgValues& x) {
        auto result = plate_mass(trial, rho, {trial.chart.data().id, x}, limits);
        REQUIRE(result);
        REQUIRE(result->size() == x.size());
        return std::move(*result);
    };
    const auto mt = apply(unit);
    const auto mx = apply(xyz);
    const PgTriple centre{1, 2 + prism.length * stretch / 2, 3 + prism.width / 2};
    const PgTriple sides{prism.h, prism.length * stretch, prism.width};
    PgTriple centroid{};
    std::array<PgTriple, 3> covariance{};
    for (unsigned a = 0; a < 3; ++a) {
        Q m{}, first{};
        for (std::size_t i = 0; i < t.size(); ++i) {
            m += t[i] * mt[i][a];
            first += t[i] * mx[i][a];
        }
        REQUIRE(m == prism.mass);
        centroid[a] = first / m;
        near(centroid[a], centre[a]);
    }
    for (unsigned a = 0; a < 3; ++a) {
        for (unsigned b = 0; b < 3; ++b)
            for (std::size_t i = 0; i < t.size(); ++i)
                covariance[a][b] +=
                    (xyz[i][a] - t[i] * centroid[a]) * (mx[i][b] - mt[i][b] * centroid[b]);
    }
    const Q trace = covariance[0][0] + covariance[1][1] + covariance[2][2];
    for (unsigned a = 0; a < 3; ++a)
        for (unsigned b = 0; b < 3; ++b) {
            Q expected{};
            if (a == b)
                for (unsigned k = 0; k < 3; ++k)
                    if (k != a)
                        expected += prism.mass * sides[k] * sides[k] / 12;
            const Q inertia = (a == b ? trace : Q{}) - covariance[a][b];
            near(inertia, expected);
        }
}

void stress(const TractionPlate& plate, const PgValues& xyz, const Prism& prism) {
    const auto trial = plate.local.trial();
    const auto& volumes = trial.patch.partition.data().volumes;
    REQUIRE(volumes.size() == 8);
    std::vector<PgSample> nodes;
    std::vector<Q> weights;
    // Interior probes only, not the quadrature used to solve equilibrium.
    // The three positive depth weights integrate 1, z and z^2 exactly.
    for (const auto& volume : volumes) {
        const auto& a = volume.vertices[0];
        const auto& b = volume.vertices[1];
        const auto& c = volume.vertices[2];
        const Q area = ((b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s)) / 2;
        for (int n : {1, 3, 5}) {
            nodes.push_back({volume, {Q(1, 3), Q(1, 3), Q(n, 6)}});
            weights.push_back(area * (volume.upper - volume.lower) * Q(n == 3 ? 2 : 3, 8));
        }
    }
    auto samples =
        pg_samples(trial.patch.transform, plate.world, nodes, {500000000, 8192}, 250000000);
    REQUIRE(samples);
    REQUIRE(samples->columns == xyz.size());
    std::vector<Vec> q(xyz.size()), zero(xyz.size());
    for (std::size_t i = 0; i < xyz.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            q[i][k] = xyz[i][k].convert_to<Scalar>();
    const auto& d = plate.local.input().data();
    const std::array layers{
        Layer{d.layer, d.density.convert_to<Scalar>(), trial.material, Fibre{{0, 1, 0}}, {}}};
    auto state = evaluate(*samples, weights, layers, {q, zero}, {100000000, 10000000});
    REQUIRE(state);
    REQUIRE(state->stress.size() == nodes.size());
    near(state->energy, prism.length * prism.width * prism.h * prism.second * prism.green / 2);
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        CAPTURE(i);
        const auto& value = state->stress[i];
        const auto& geo = samples->geometry[i];
        REQUIRE(value.layer == 1);
        const Q depth = Q(static_cast<int>(i % 3) - 1, 3) * prism.h;
        REQUIRE(geo.g == 1);
        REQUIRE(geo.position[0].a + geo.position[0].b == 1 + depth);
        near(value.determinant, prism.stretch);
        near(value.energy, prism.green * prism.second / 2);
        for (unsigned a = 0; a < 3; ++a)
            for (unsigned b = 0; b < 3; ++b) {
                const bool axial = a == 1 && b == 1;
                const Q second = axial ? prism.second : Q{};
                const Q nominal = prism.stretch * second;
                near(value.deformation[a][b], axial ? prism.stretch : Q(a == b ? 1 : 0));
                near(value.second_piola[a][b], second);
                near(value.first_piola[a][b], nominal);
                near(value.cauchy[a][b], nominal);
            }
    }
}
} // namespace
void probes(const TractionPlate& plate, const structure::shell::PlateAction& action,
            structure::PgTraceLimits limits) {
    const Prism prism;
    const auto xyz = world_positions(plate, action.position);
    mass_properties(plate, world_positions(plate, plate.local.reference()), prism, 1, limits);
    mass_properties(plate, xyz, prism, prism.stretch, limits);
    stress(plate, xyz, prism);
}
} // namespace uvlas::io::traction_test
