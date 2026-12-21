#include "io/test_traction_probes.hpp"
#include "structure/pg_dynamics.hpp"
#include "structure/pg_stiffness.hpp"

#include <boost/math/constants/constants.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>

namespace uvlas::io::traction_test {
namespace {
using namespace structure;
using namespace structure::shell;
using Q = Rational;
using S = boost::multiprecision::cpp_bin_float_quad;
using Row = std::vector<S>;
using Matrix = std::vector<Row>;

template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        FAIL(x.error().operation.data() << " code " << static_cast<int>(x.error().code));
    return std::move(*x);
}
S dot(const Row& a, const Row& b) {
    S r = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        r += a[i] * b[i];
    return r;
}
Row apply_matrix(const Matrix& a, const Row& q) {
    Row out(q.size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = dot(a[i], q);
    return out;
}
// Test-only inverse iteration near the selected band. No modal census.
Row candidate(const Matrix& mass, const PlateSystem& tangent, Row v) {
    const auto n = v.size();
    Matrix lu(n, Row(n));
    const S scale = tangent.scale.convert_to<S>();
    const S shift = 15700000; // rad^2/s^2, search near 630 Hz.
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i <= j; ++i)
            lu[i][j] = lu[j][i] =
                scale * tangent.tangent[j * (j + 1) / 2 + i].convert_to<S>() - shift * mass[i][j];
    // Symmetric LDL^T. A zero pivot fails this fixture.
    for (std::size_t k = 0; k < n; ++k) {
        REQUIRE(lu[k][k] != 0);
        for (auto i = k + 1; i < n; ++i) {
            const S l = lu[i][k] / lu[k][k];
            for (auto j = i; j < n; ++j)
                lu[j][i] -= l * lu[j][k];
            lu[i][k] = l;
        }
    }
    for (unsigned step = 0; step < 20; ++step) {
        v = apply_matrix(mass, v);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = 0; k < i; ++k)
                v[i] -= lu[i][k] * v[k];
        for (auto i = n; i-- > 0;) {
            v[i] /= lu[i][i];
            for (auto j = i + 1; j < n; ++j)
                v[i] -= lu[j][i] * v[j];
        }
        const S norm = sqrt(dot(v, apply_matrix(mass, v)));
        REQUIRE(norm > 0);
        for (auto& x : v)
            x /= norm;
    }
    return v;
}

Matrix reduced_mass(const PlateTrial& trial, const Q& rho, PgTraceLimits limits) {
    const auto& chart = trial.chart;
    const auto id = chart.data().id;
    const auto m = chart.data().free_columns.size();
    Matrix mass(3 * m, Row(3 * m));
    PgValues unit(m);
    // Three independent RHS at once: both the mass and the translational
    // support chart are scalar operators repeated on the Cartesian axes.
    for (std::size_t k = 0; k < m; k += 3) {
        for (unsigned a = 0; a < 3 && k + a < m; ++a)
            unit[k + a][a] = 1;
        const auto x = take(chart.tangent({id, unit}, limits));
        const auto y = take(plate_mass(trial, rho, {id, x}, limits));
        const auto r = take(chart.transpose({id, y}, limits));
        for (unsigned a = 0; a < 3 && k + a < m; ++a) {
            unit[k + a][a] = 0;
            for (std::size_t i = 0; i < m; ++i)
                for (unsigned b = 0; b < 3; ++b)
                    mass[3 * i + b][3 * (k + a) + b] = r.free_force[i][a].convert_to<S>();
        }
    }
    return mass;
}
// Check physical positions, independent of a mode's arbitrary sign. The fixed-free
// axial wave has a sine shape; mass normalization makes the tip sqrt(2/M).
void shape(const TractionPlate& plate, const PgValues& mode) {
    const auto trial = plate.local.trial();
    std::vector<PgSample> probes;
    for (unsigned k = 0; k <= 2; ++k) {
        const PgPoint target{Q(k, 2), Q(1, 2)};
        for (const auto& volume : trial.patch.partition.data().volumes) {
            const auto& v = volume.vertices;
            auto it = std::find(v.begin(), v.end(), target);
            if (it == v.end())
                continue;
            const auto local = it - v.begin();
            probes.push_back({volume, {local == 1 ? 1 : 0, local == 2 ? 1 : 0, Q(1, 2)}});
            break;
        }
    }
    REQUIRE(probes.size() == 3);
    const auto samples =
        take(pg_samples(trial.patch.transform, plate.world, probes, {500000000, 8192}, 250000000));
    REQUIRE(mode.size() == samples.columns);
    std::array<PgTriple, 3> values{};
    for (std::size_t k = 0; k < 3; ++k) {
        REQUIRE(samples.geometry[k].g == 1);
        for (std::size_t i = 0; i < mode.size(); ++i) {
            const auto& shape_value = samples.shapes[k * mode.size() + i].value;
            for (unsigned a = 0; a < 3; ++a)
                for (unsigned b = 0; b < 3; ++b)
                    values[k][a] +=
                        (shape_value.a + shape_value.b) * plate.world.rotation[a][b] * mode[i][b];
        }
    }
    const S mass = S(7850) * 2 * 2 * 254 / 100000;
    const S tip = sqrt(2 / mass);
    const S sign = values[2][1] < 0 ? -1 : 1;
    for (std::size_t k = 0; k < 3; ++k) {
        const S ratio = sign * values[k][1].convert_to<S>() / tip;
        const S exact = sin(S(k) * boost::math::constants::pi<S>() / 4);
        CAPTURE(k, ratio, exact);
        REQUIRE(abs(ratio - exact) < S("1e-12"));
        for (const unsigned a : {0U, 2U})
            REQUIRE(abs(values[k][a].convert_to<S>()) < S("1e-12") * tip);
    }
}
} // namespace
void axial_mode(const TractionPlate& plate, const structure::shell::PlateAction& action,
                structure::PgTraceLimits limits) {
    const auto trial = plate.local.trial();
    const auto& chart = trial.chart.data();
    const auto& rho = plate.local.input().data().density;
    const auto& free = chart.free_columns;
    PgValues x;
    Row initial(3 * free.size());
    for (auto j : free) {
        initial[3 * x.size()] = action.direction[j][0].convert_to<S>();
        x.push_back(action.position[j]);
    }
    const auto prepared = take(PlateStiffness::prepare(trial, 256, {limits, limits}));
    const auto tangent = take(prepared.assemble({chart.id, x}, limits));
    REQUIRE(tangent.order == initial.size());
    const auto mass = reduced_mass(trial, rho, limits);
    const auto v = candidate(mass, tangent, std::move(initial));
    PgValues q(free.size());
    for (std::size_t i = 0; i < v.size(); ++i)
        q[i / 3][i % 3] = Q(v[i]);
    const auto response =
        take(plate_action(trial, {chart.id, x}, {chart.id, q}, {}, {limits, limits}));
    REQUIRE(response.position == action.position);
    shape(plate, response.direction);
    const auto mq = take(plate_mass(trial, rho, {chart.id, response.direction}, limits));
    const auto reduced = take(trial.chart.transpose({chart.id, mq}, limits));
    const auto& k = response.linearized.dual.free_force;
    const auto& m = reduced.free_force;
    Q stiffness{}, norm{};
    for (std::size_t i = 0; i < q.size(); ++i)
        for (unsigned a = 0; a < 3; ++a) {
            stiffness += q[i][a] * k[i][a];
            norm += q[i][a] * m[i][a];
        }
    REQUIRE(abs(norm - 1) < Q(1, 1000000000000LL));
    const Q eigen = stiffness / norm;
    Q err{}, scale{};
    for (std::size_t i = 0; i < q.size(); ++i)
        for (unsigned a = 0; a < 3; ++a) {
            const Q e = k[i][a] - eigen * m[i][a];
            err += e * e;
            scale += k[i][a] * k[i][a];
        }
    const S rel = sqrt((err / scale).convert_to<S>());
    const S frequency = sqrt(eigen.convert_to<S>()) / (2 * boost::math::constants::pi<S>());
    const S stretch = S(1025) / 1024;
    // Independent fixed-free wave: P'(lambda) = E (3 lambda^2 - 1) / 2,
    // f1 = sqrt(P' / rho0) / (4 L0). No matrix entry enters the reference.
    const S expected = sqrt(S(200000000000LL) * (3 * stretch * stretch - 1) / (2 * 7850)) / (4 * 2);
    CAPTURE(rel, frequency, expected);
    REQUIRE(rel < S("1e-12"));
    REQUIRE(abs(frequency / expected - 1) < S("1e-12"));
}
} // namespace uvlas::io::traction_test
