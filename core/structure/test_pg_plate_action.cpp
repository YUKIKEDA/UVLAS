#include "structure/pg_plate.hpp"
#include "structure/pg_plate_action.hpp"

#include <Eigen/LU>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <utility>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using uvlas::numeric::Code;
using Q = Rational;
constexpr PgTraceLimits cap{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
constexpr PlateLimits plan{cap, cap};
template <class T>
T take(uvlas::numeric::Result<T> value) {
    if (!value)
        FAIL(value.error().operation.data()
             << " code " << static_cast<unsigned>(value.error().code));
    return std::move(*value);
}
struct Plate {
    PgTransform t;
    PgPartition p;
    PgFrame frame;
    PgSparseChart chart;
    PgValues reference;
    std::vector<Q> translation;
    [[nodiscard]] PlateTrial trial() const {
        return {chart, {87, t, p, frame}, {12, 0}};
    }
    [[nodiscard]] PgValues free(const PgValues& x) const {
        PgValues out;
        out.reserve(chart.data().free_columns.size());
        for (auto j : chart.data().free_columns)
            out.push_back(x[j]);
        return out;
    }
    [[nodiscard]] PlateAction run(const PgValues& q, const PgValues& v,
                                  const PlateLoad& load) const {
        const auto id = chart.data().id;
        const auto r = free(q), dr = free(v);
        auto action = take(plate_action(trial(), {id, r}, {id, dr}, load, plan));
        REQUIRE(action.position == q);
        REQUIRE(action.direction == v);
        return action;
    }
    void mode(PgValues& v, unsigned field, unsigned axis, const Q& scale = 1) const {
        const auto coefficients = take(t.required(field));
        for (const auto& x : coefficients)
            v[x.column][axis] += scale * x.weight;
    }
};
Plate make_plate(const Q& h) {
    const auto dictionary =
        take(PgDictionary::make({1, 0, 1, 0, {}}, {21, 933, 10'000'000, 1'000'000, 2'000'000'000}));
    const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    auto b = take(PgRank::make(dictionary, square, {4, 4, 1'000'000'000, 128, 4}));
    const PgMesh mesh{{{0, 0}, {1, 0}, {1, 1}, {0, 1}},
                      {h, h, h, h},
                      {{0, 1, 2}, {0, 2, 3}},
                      {{7, -1, 1}},
                      {},
                      {}};
    auto p = take(PgPartition::make(b, mesh, {100, 1000, 1000, 10000, 1000000, 4096, 0}));
    constexpr PgTransformLimits limits{1'000'000'000, 200'000'000'000};
    auto gram = take(PgPlate::integrate(std::move(b), {1, h}, 224, limits));
    auto t = take(std::move(gram).condition(256, 192, limits));
    const PgFrame f{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, 1};
    const auto& d = p.data();
    std::vector<PgTraceSegment> chain;
    for (std::size_t i = 0; i < d.edges.size(); ++i) {
        const auto& e = d.edges[i];
        const auto& a = d.vertices[e.first];
        const auto& z = d.vertices[e.second];
        if (e.domain && a.s == 0 && z.s == 0)
            chain.push_back({i, a.t, z.t, 0, 1});
    }
    REQUIRE(chain.size() == 2);
    const auto support = take(PgTrace::make({t, p, f, chain, {}}, nullptr, nullptr, cap));
    constexpr PgChartLimits chart_limits{cap, 1, 1, 1024, 1024, 1000000};
    auto g = take(PgGlobalConstraints::prepare(std::array{PgGlobalPatch{87, t, p, f}},
                                               std::array{PgConstraintSource{38, support, 0, {}}},
                                               chart_limits));
    auto chart = take(PgSparseChart::prepare(std::move(g), chart_limits));
    return {std::move(t),
            std::move(p),
            f,
            std::move(chart),
            support.data().reference.values,
            support.data().translation};
}
void equilibrium(const PlateResidual& r) {
    for (const auto& x : r.dual.free_force)
        REQUIRE(x == PgTriple{});
    for (std::size_t j = 0; j < r.internal.size(); ++j)
        for (unsigned c = 0; c < 3; ++c)
            REQUIRE(r.internal[j][c] == r.applied[j][c] + r.support[j][c]);
}
Q dot(const PgValues& x, const PgValues& y) {
    Q value = 0;
    for (std::size_t j = 0; j < x.size(); ++j)
        for (unsigned c = 0; c < 3; ++c)
            value += x[j][c] * y[j][c];
    return value;
}
PgTriple force(const Plate& a, const PgValues& x) {
    PgTriple out{};
    for (std::size_t j = 0; j < x.size(); ++j)
        for (unsigned c = 0; c < 3; ++c)
            out[c] += a.translation[j] * x[j][c];
    return out;
}
Q moment_y(const Plate& a, const PgValues& x) {
    Q out = 0;
    for (std::size_t j = 0; j < x.size(); ++j)
        out += a.reference[j][2] * x[j][0] - a.reference[j][0] * x[j][2];
    return out;
}
TEST_CASE("PG cantilever finite axial strain gives the analytical nominal traction and tangent",
          "[pg][SH-D04][SH-D05][N4-04]") {
    const Q h(1, 8), stretch(5, 4);
    const auto a = make_plate(h);
    auto q = a.reference;
    PgValues v(q.size());
    a.mode(q, 0, 0, stretch - 1);
    a.mode(v, 0, 0);
    const Q strain = (stretch * stretch - 1) / 2;
    const Q stress = 12 * strain * stretch, derivative = 12 * (strain + stretch * stretch);
    PlateLoad load{};
    load.value.constant[0] = stress;
    load.variation.constant[0] = derivative;
    const auto action = a.run(q, v, load);
    equilibrium(action.residual);
    equilibrium(action.linearized);
    REQUIRE(action.energy == 6 * strain * strain * h);
    // Constant stress at a separate interior material point.
    const auto point = take(pg_samples(
        a.t, a.frame, std::array{PgSample{a.p.data().volumes.front(), {Q(1, 3), Q(1, 4), Q(1, 5)}}},
        {100'000'000, 4096}, 100'000'000));
    std::vector<Vec> field(q.size()), direction(v.size());
    for (std::size_t i = 0; i < q.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            field[i][j] = q[i][j].convert_to<Scalar>();
            direction[i][j] = v[i][j].convert_to<Scalar>();
        }
    const std::array layers{Layer{7, 1, a.trial().material, Fibre{{1, 0, 0}}, {}}};
    const auto independent =
        take(evaluate(point, std::array{Q(1)}, layers, {field, direction}, {100'000'000, 500'000}));
    const auto& material = independent.stress.front();
    REQUIRE(abs(material.first_piola[0][0] - stress.convert_to<Scalar>()) < Scalar("1e-32"));
    REQUIRE(abs(material.delta_piola[0][0] - derivative.convert_to<Scalar>()) < Scalar("1e-32"));
    REQUIRE(force(a, action.residual.support) == PgTriple{-h * stress, 0, 0});
    REQUIRE(force(a, action.linearized.support) == PgTriple{-h * derivative, 0, 0});
    REQUIRE(dot(v, action.residual.internal) == h * stress);
    REQUIRE(dot(v, action.linearized.internal) == h * derivative);
}
// Test-only dense KKT. Build the tangent independently by Gauss integration
// of individual conditioned shape gradients. Use original physical rows of
// C, with no coefficients from the chart's sparse triangular factors.
using Matrix = Eigen::MatrixXd;
using Column = Eigen::VectorXd;
using Index = Eigen::Index;
struct Gauss {
    double x, w;
};
constexpr std::array<Gauss, 10> surface{{{-0.9739065285171717, 0.06667134430868814},
                                         {-0.8650633666889845, 0.1494513491505806},
                                         {-0.6794095682990244, 0.21908636251598204},
                                         {-0.4333953941292472, 0.26926671930999635},
                                         {-0.1488743389816312, 0.29552422471475287},
                                         {0.1488743389816312, 0.29552422471475287},
                                         {0.4333953941292472, 0.26926671930999635},
                                         {0.6794095682990244, 0.21908636251598204},
                                         {0.8650633666889845, 0.1494513491505806},
                                         {0.9739065285171717, 0.06667134430868814}}};
constexpr std::array<Gauss, 3> transverse{
    {{-0.7745966692414834, 5.0 / 9}, {0, 8.0 / 9}, {0.7745966692414834, 5.0 / 9}}};
std::array<double, 11> powers(double x) {
    std::array<double, 11> out{1};
    for (unsigned i = 1; i < out.size(); ++i)
        out[i] = x * out[i - 1];
    return out;
}
Matrix direct_stiffness(const Plate& a, double h) {
    const auto n = static_cast<Index>(a.reference.size());
    const auto& b = a.t.basis();
    std::array<Matrix, 3> gradients;
    for (auto& g : gradients)
        g = Matrix::Zero(1200, n);
    const auto face_weight = 1.0 / 32;
    for (unsigned i = 0; i < a.reference.size(); ++i) {
        const auto shape = take(a.t.column(i));
        for (const auto& term : shape) {
            const auto& row = b.rows.at(term.column);
            const auto [p, q] = row.power;
            const auto r = static_cast<unsigned>(row.field);
            REQUIRE(p <= 10);
            REQUIRE(q <= 10);
            REQUIRE(r <= 2);
            const double coefficient = term.weight.convert_to<double>() / (r == 2 ? 2.0 : 1.0);
            Index at = Index{300} * (2 * row.s + row.t);
            for (auto u : surface)
                for (auto v : surface)
                    for (auto z : transverse) {
                        const auto x = powers(u.x), y = powers(v.x), w = powers(z.x * h / 2);
                        const double scale =
                            coefficient * std::sqrt(h * face_weight * u.w * v.w * z.w);
                        if (p > 0)
                            gradients[0](at, i) += scale * 4 * p * x[p - 1] * y[q] * w[r];
                        if (q > 0)
                            gradients[1](at, i) += scale * 4 * q * x[p] * y[q - 1] * w[r];
                        if (r > 0)
                            gradients[2](at, i) += scale * r * x[p] * y[q] * w[r - 1];
                        ++at;
                    }
        }
    }
    // nu=0: delta P = 6 (H + H^T). Use component-major order only in this oracle.
    Matrix k = Matrix::Zero(3 * n, 3 * n);
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const Matrix m = 6 * gradients[j].transpose() * gradients[i];
            k.block(i * n, j * n, n, n) += m;
            if (i == j)
                for (unsigned c = 0; c < 3; ++c)
                    k.block(c * n, c * n, n, n) += m;
        }
    return k;
}
Column flatten(const PgValues& x) {
    const auto n = static_cast<Index>(x.size());
    Column out(3 * n);
    for (std::size_t j = 0; j < x.size(); ++j)
        for (unsigned c = 0; c < 3; ++c)
            out(c * n + static_cast<Index>(j)) = x[j][c].convert_to<double>();
    return out;
}
void compare_kkt(const Plate& a, const PlateAction& action, const Q& h) {
    const auto& g = a.chart.equations().data();
    const auto& pivots = a.chart.data().pivots;
    const auto n = static_cast<Index>(g.columns), m = static_cast<Index>(pivots.size());
    Matrix c = Matrix::Zero(3 * m, 3 * n);
    for (std::size_t j = 0; j < pivots.size(); ++j) {
        for (const auto& e : g.entries(pivots[j].original))
            for (unsigned k = 0; k < 3; ++k)
                c(k * m + static_cast<Index>(j), k * n + e.column) = e.weight.convert_to<double>();
    }
    // Reorthogonalize the selected original equations twice. The polynomial
    // coefficient rows differ widely in magnitude. Keep every selected row.
    for (Index i = 0; i < c.rows(); ++i) {
        for (unsigned pass = 0; pass < 2; ++pass)
            for (Index j = 0; j < i; ++j)
                c.row(i) -= c.row(i).dot(c.row(j)) * c.row(j);
        REQUIRE(c.row(i).norm() > 0);
        c.row(i).normalize();
    }
    Matrix matrix = Matrix::Zero(3 * (n + m), 3 * (n + m));
    matrix.topLeftCorner(3 * n, 3 * n) = direct_stiffness(a, h.convert_to<double>());
    matrix.bottomLeftCorner(3 * m, 3 * n) = c;
    matrix.topRightCorner(3 * n, 3 * m) = c.transpose();
    Column rhs = Column::Zero(3 * (n + m));
    rhs.head(3 * n) = flatten(action.linearized.applied);
    const Column answer = matrix.partialPivLu().solve(rhs);
    const Column physical = -c.transpose() * answer.tail(3 * m);
    const auto expected = flatten(action.linearized.support);
    const auto displacement = flatten(action.direction);
    const double force_error = (physical - expected).norm() / expected.norm();
    const double displacement_error =
        (answer.head(3 * n) - displacement).norm() / displacement.norm();
    const double residual = (matrix * answer - rhs).norm() / rhs.norm();
    const double stiffness_error =
        (matrix.topLeftCorner(3 * n, 3 * n) * displacement - flatten(action.linearized.internal))
            .norm() /
        expected.norm();
    const double constraint_error = (c * displacement).norm() / displacement.norm();
    CAPTURE(n, m, force_error, displacement_error, residual, stiffness_error, constraint_error);
    REQUIRE(stiffness_error < 1e-7);
    REQUIRE(constraint_error < 1e-7);
    REQUIRE(residual < 1e-7);
    REQUIRE(force_error < 1e-7);
    REQUIRE(displacement_error < 1e-7);
}
TEST_CASE("PG cantilever pure bending reproduces the through-thickness couple",
          "[pg][SH-D04][SH-D05][N4-04]") {
    for (const auto& h : std::array<Q, 2>{Q(1, 8), Q(1, 64)}) {
        const auto a = make_plate(h);
        PgValues v(a.reference.size());
        a.mode(v, 3, 0);
        a.mode(v, 19, 2);
        PlateLoad load{};
        load.variation.slope[0] = -12;
        const auto action = a.run(a.reference, v, load);
        equilibrium(action.residual);
        equilibrium(action.linearized);
        const Q rigidity = h * h * h;
        REQUIRE(force(a, action.linearized.support) == PgTriple{});
        REQUIRE(moment_y(a, action.linearized.support) == rigidity);
        REQUIRE(moment_y(a, action.linearized.applied) == -rigidity);
        REQUIRE(dot(v, action.linearized.internal) == rigidity);
        REQUIRE(dot(v, action.linearized.applied) == rigidity);
        // The free-edge midplane deflection for the end couple EI is 1/2.
        const auto& data = a.p.data();
        const auto it = std::ranges::find_if(
            data.volumes, [](const PgVolumeTriangle& t) { return t.vertices[1].s == 1; });
        REQUIRE(it != data.volumes.end());
        const auto point = take(pg_samples(a.t, a.frame, std::array{PgSample{*it, {1, 0, Q(1, 2)}}},
                                           {100'000'000, 4096}, 100'000'000));
        Q tip = 0;
        for (std::size_t j = 0; j < action.direction.size(); ++j) {
            const auto& value = point.shapes[j].value;
            tip += action.direction[j][2] * (value.a + value.b);
        }
        REQUIRE(tip == Q(1, 2));
        compare_kkt(a, action, h);
    }
}
TEST_CASE("PG cantilever fails closed on a foreign basis, inverted state or insufficient resources",
          "[pg][SH-D04][SH-D05][N4-04]") {
    const auto a = make_plate(Q(1, 8));
    const auto r = a.free(a.reference);
    const auto id = a.chart.data().id;
    const PgChartInput x{id, r};
    auto trial = a.trial();
    const auto fails = [&](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    ++trial.patch.physical;
    fails(plate_action(trial, x, x, {}, plan), Code::StaleGeneration);
    --trial.patch.physical;
    auto inverted = a.reference;
    a.mode(inverted, 0, 0, -2);
    const auto q = a.free(inverted);
    fails(plate_action(trial, {id, q}, x, {}, plan), Code::GeometryInvalid);
    auto small = plan;
    small.integration.bytes = 1;
    fails(plate_action(trial, x, x, {}, small), Code::ResourceExceeded);
    small = plan;
    small.integration.actions = 1;
    fails(plate_action(trial, x, x, {}, small), Code::ResourceExceeded);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    fails(plate_action(trial, x, x, {}, plan, stop.get_token()), Code::Cancelled);
    trial.material.young = ldexp(Scalar(1), 50000);
    fails(plate_action(trial, x, x, {}, plan), Code::ResourceExceeded);
    trial.material.young = 12;
    trial.material.poisson = Scalar(1) / 2;
    fails(plate_action(trial, x, x, {}, plan), Code::InvalidInput);
    REQUIRE(plate_action(a.trial(), x, x, {}, plan));
}

} // namespace
