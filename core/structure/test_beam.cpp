#include "structure/beam.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace uvlas::structure::beam;
using uvlas::numeric::Code;
void close_to(const Real& value, const Real& expected, const Real& tolerance = Real("1e-70")) {
    INFO(value << " expected " << expected);
    REQUIRE(abs(value - expected) < tolerance);
}
Section material() {
    Section s{};
    s.free_warping = true;
    s.source = "analytical";
    for (std::size_t i = 0; i < 6; ++i)
        s.stiffness[i][i] = 10;
    s.half_y = s.half_z = Real("0.1");
    s.centre = {0, Real("0.03"), Real("-0.04")};
    s.line_mass = 2;
    s.inertia[0][0] = Real("0.005");
    s.inertia[1][1] = Real("0.003");
    s.inertia[2][2] = Real("0.004");
    return s;
}
Rotation turn(const Point& a) {
    const auto q = Rotation::exponential(a);
    REQUIRE(q.has_value());
    return *q;
}
Nodes straight() {
    Nodes n{};
    n[1].origin[0] = 2;
    return n;
}
Element make(const Section& s = material(), const Nodes& n = straight(), const Real& scale = 1) {
    const auto e = Element::prepare(n, 2 / scale, scale, s);
    REQUIRE(e.has_value());
    return *e;
}
TEST_CASE("A circular arc follows the screw and stays objective past pi",
          "[BM-D01][BM-D04][BM-D06]") {
    const auto e = make();
    const Real t("1.5"), r = 2 / t, y("0.06");
    for (int i = 0; i < 3; ++i) {
        Nodes n{};
        for (std::size_t j = 0; j < 2; ++j) {
            const Real a = t * (Real(i) + j);
            n[j] = {{3 + r * sin(a), 4 - r * cos(a), 5}, turn({0, 0, a})};
        }
        const auto u = e.evaluate(n);
        REQUIRE(u.has_value());
        for (std::size_t k = 0; k < 5; ++k)
            close_to(u->strain[k], 0);
        close_to(u->strain[5], 1 / r);
        close_to(u->energy, 10 / (r * r));
        const auto p = e.point(n, 1, y, 0, {});
        REQUIRE(p.has_value());
        const Real mid = t * (Real(i) + Real("0.5"));
        close_to(p->position[0], 3 + (r - y) * sin(mid));
        close_to(p->position[1], 4 - (r - y) * cos(mid));
        close_to(p->rotation[0][0], cos(mid));
        const auto ref = make(material(), n).evaluate(n);
        REQUIRE(ref.has_value());
        close_to(ref->energy, 0);
    }
}
TEST_CASE("Section strains retain shear twist and sub-double extension",
          "[BM-D01][BM-D03][BM-D08]") {
    const auto e = make();
    auto n = straight();
    n[1].origin[1] = 1;
    n[1].origin[2] = -2;
    const auto shear = e.evaluate(n);
    REQUIRE(shear.has_value());
    close_to(shear->energy, Real("12.5"));
    close_to(shear->force[7], 5);
    close_to(shear->force[8], -10);
    for (const Real& angle : {Real("1e-40"), Real("3.14149")}) {
        n = straight();
        n[1].orientation = turn({angle, 0, 0});
        n[1].origin[0] += Real("1e-40");
        const auto u = e.evaluate(n);
        REQUIRE(u.has_value());
        close_to(u->strain[3], angle / 2);
        close_to(u->force[9], 5 * angle);
        close_to(u->force[6], Real("5e-40"));
        close_to(u->tangent[0][6], -5);
    }
}
TEST_CASE("Independent planar chord energy differentiates the prestressed tangent",
          "[BM-D02][BM-D03][BM-D06]") {
    auto s = material();
    for (auto& row : s.stiffness)
        for (auto& k : row)
            k += 1;
    s.initial_strain = {1, 2, 3, 4, 5, 6};
    s.residual_energy = 7;
    auto n = straight();
    n[1].origin[1] = 1;
    n[1].orientation = turn({0, 0, 1});
    const Increment v{2, -3, 0, 0, 0, 1, -1, 4, 0, 0, 0, -3};
    // Chord in the midpoint frame divided by sinc(half-angle).
    const auto energy = [](const Real& h) {
        const Real x = 2 - 3 * h, y = 1 + 7 * h, mid = Real("0.5") - h, d = Real("0.5") - 2 * h;
        const Real a = (x * cos(mid) + y * sin(mid)) * d / (2 * sin(d)) - 2;
        const Real b = (-x * sin(mid) + y * cos(mid)) * d / (2 * sin(d)) - 2;
        const Real c = d - 6, sum = a + b + c - 12;
        return 14 + 10 * (a * a + b * b + c * c + 50) + sum * sum;
    };
    const Real h("1e-19");
    for (int scale : {1, 2}) {
        const auto u = make(s, straight(), scale).evaluate(n);
        REQUIRE(u.has_value());
        close_to(u->energy, energy(0));
        Real grad{}, hess{};
        for (std::size_t i = 0; i < 12; ++i) {
            grad += u->force[i] * v[i];
            for (std::size_t j = 0; j < 12; ++j)
                hess += v[i] * u->tangent[i][j] * v[j];
        }
        close_to(grad, (energy(h) - energy(-h)) / (2 * h), Real("1e-30"));
        close_to(hess, (energy(h) + energy(-h) - 2 * energy(0)) / (h * h), Real("1e-30"));
    }
}
TEST_CASE("Eccentric section spin gives parallel-axis inertia and centripetal bias",
          "[BM-D05][BM-D06]") {
    const auto s = material();
    const auto e = make(s);
    Increment v{};
    v[3] = v[9] = 3;
    const auto p = e.point(straight(), 1, s.centre[1], s.centre[2], v);
    REQUIRE(p.has_value());
    close_to(p->velocity[1], Real("0.12"));
    close_to(p->velocity[2], Real("0.09"));
    close_to(p->angular_velocity[0], 3);
    const auto f = p->pullback({1, 2, 3}, {4, 5, 6});
    REQUIRE(f.has_value());
    close_to(3 * ((*f)[3] + (*f)[9]), Real("12.51"));
    const Real a = sqrt(Real(3) / 5);
    const std::array<Station, 3> rule{
        {{1 - a, Real(5) / 9}, {1, Real(8) / 9}, {1 + a, Real(5) / 9}}};
    const auto m = e.inertia(straight(), v, rule);
    REQUIRE(m.has_value());
    close_to(m->energy, Real("0.09"));
    close_to(m->mass[3][3] + 2 * m->mass[3][9] + m->mass[9][9], Real("0.02"));
    close_to(m->bias[1] + m->bias[7], Real("-1.08"));
    close_to(m->bias[2] + m->bias[8], Real("1.44"));
    REQUIRE_FALSE(e.inertia(straight(), v, {}));
}
TEST_CASE("Invalid sections and trial states cannot replace accepted geometry",
          "[BM-D02][BM-D04][BM-D07][BM-D09]") {
    auto s = material();
    s.free_warping = false;
    REQUIRE_FALSE(Element::prepare(straight(), 2, 1, s));
    s = material();
    s.inertia[0][0] = 1;
    REQUIRE_FALSE(Element::prepare(straight(), 2, 1, s));
    s = material();
    s.stiffness[0][1] = Real("9e-12");
    REQUIRE(Element::prepare(straight(), 2, 1, s));
    s.stiffness[0][1] = Real("11e-12");
    REQUIRE_FALSE(Element::prepare(straight(), 2, 1, s));
    s.stiffness[0][1] = s.stiffness[1][0] = Real("9.999999999999");
    REQUIRE_FALSE(Element::prepare(straight(), 2, 1, s));
    const auto e = make();
    auto n = straight();
    n[1].orientation = turn({Real("3.1415"), 0, 0});
    const auto singular = e.evaluate(n);
    REQUIRE_FALSE(singular);
    REQUIRE(singular.error().code == Code::ChartSingular);
    n[1].orientation = turn({0, 0, 1});
    n[1].origin[0] = Real("0.01");
    REQUIRE_FALSE(e.evaluate(n));
    REQUIRE_FALSE(Element::prepare(n, 2, 1, material()));
    n[1].origin[0] = -1;
    REQUIRE_FALSE(e.evaluate(n));
    n[1].origin[0] = std::numeric_limits<Real>::infinity();
    REQUIRE_FALSE(e.evaluate(n));
    const auto parent = e.evaluate(straight());
    REQUIRE(parent.has_value());
    close_to(parent->energy, 0);
}
TEST_CASE("Rectangular free torsion agrees with the transverse Poisson sine series",
          "[BM-D02][BM-D07]") {
    Rectangle r{Real(".004"), Real(".025"),   2700,           Real("70e9"),
                Real(".33"),  Real(".00008"), Real(".00007"), "Poisson verification"};
    const auto sec = rectangular_section(r);
    REQUIRE(sec);
    const Real g = r.young / (2 * (1 + r.poisson));
    close_to(sec->stiffness[1][1], g * r.shear_area_y);
    close_to(sec->stiffness[2][2], g * r.shear_area_z);
    close_to(sec->line_mass, Real(".27"));
    // Solve -Delta phi=2 on an a by b rectangle with phi=0 on
    // its boundary. J=2 integral(phi). Bound both omitted tails by
    // sum(m>N) m^-4 <= 1/(3N^3) and sum(n>=1) n^-2 < 2.
    constexpr double a = .004, b = .025;
    const double scale = 256 * a * b / std::pow(std::numbers::pi, 6);
    const double j = (sec->stiffness[3][3] / g).convert_to<double>();
    for (const int count : {63, 255, 1023}) {
        double partial = 0;
        for (int m = 1; m <= count; m += 2)
            for (int n = 1; n <= count; n += 2) {
                const double u = m * m, v = n * n;
                partial += 1 / (u * v * (u / (a * a) + v / (b * b)));
            }
        const double tail = 2 * (a * a + b * b) / (3 * std::pow(count, 3));
        REQUIRE(j > scale * partial);
        REQUIRE(j < scale * (partial + tail));
    }
    std::swap(r.width, r.height);
    const auto rotated = rectangular_section(r);
    REQUIRE(rotated);
    close_to(rotated->stiffness[3][3], sec->stiffness[3][3]);
    close_to(rotated->inertia[1][1], sec->inertia[2][2]);
    r.shear_area_z = 0;
    REQUIRE_FALSE(rectangular_section(r));
    r.shear_area_z = r.shear_area_y;
    r.poisson = Real(".5");
    REQUIRE_FALSE(rectangular_section(r));
}
TEST_CASE("Attachment offsets retain all components outside material sections",
          "[BM-D06][CN-D02]") {
    auto n = straight();
    const auto length = arc_length(n);
    REQUIRE(length);
    close_to(*length, 2);
    const auto e = make();
    const auto p = e.attachment(n, 1, {Real(".02"), 0, Real(".12")}, {});
    REQUIRE(p);
    close_to(p->position[0], Real("1.02"));
    close_to(p->position[2], Real(".12"));
    REQUIRE_FALSE(e.point(n, 1, 0, Real(".12"), {}));
    REQUIRE_FALSE(e.attachment(n, 3, {}, {}));
    n[1] = n[0];
    REQUIRE_FALSE(arc_length(n));
}
} // namespace
