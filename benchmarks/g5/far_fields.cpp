// Compare projected values, all 13 columns and Gauss diagnostics across builds.
#include "aero/induction.hpp"

#include <array>
#include <iostream>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;

Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
bool check(P1Precision precision, double scale, double core, double side) {
    std::array vertices{xyz(0, 0, 0), xyz(scale, .125 * scale, .25 * scale),
                        xyz(.125 * scale, .75 * scale, -.125 * scale)};
    vertices[1][0].lo = scale * 0x1p-55;
    std::array<Point, 3> points{};
    std::array<Edge, 3> edges{};
    Triangle tri{{0}, {}, {}};
    for (std::size_t i = 0; i < 3; ++i) {
        points[i] = {{i}, {0}, 0, vertices[i], vertices[i]};
        edges[i] = {{i}, {i}, {(i + 1) % 3}};
        tri.vertices[i] = {i};
        tri.boundary[i] = {{i}, 1};
    }
    const std::array faces{Face{{0}, Bound{}, tri}};
    auto mesh = Topology::build({points, edges, faces, {}});
    if (!mesh)
        return false;
    auto contact = Contact::check(*mesh, {10, 10});
    if (!contact)
        return false;
    const FreePoint target{xyz(7 * side * scale, 11 * scale, 12 * scale)};
    auto value =
        evaluate_p1({*contact, {0}, target, {0}, {core * scale, 0}}, {precision, 1e-9, 1e-9});
    if (!value || value->branch != P1Branch::Gauss12 || !value->difference)
        return false;
    auto save = [](const P1Enclosure& x) {
        std::cout << x.center.hi << ' ' << x.center.lo << ' ' << x.radius << ' ' << x.exponent
                  << '\n';
    };
    for (const auto& row : value->basis)
        for (const auto& x : row)
            save(x);
    for (const auto& row : value->jacobian)
        for (const auto& col : row)
            for (const auto& x : col)
                save(x);
    for (double x : value->difference->basis)
        std::cout << x << '\n';
    for (const auto& row : value->difference->jacobian)
        for (double x : row)
            std::cout << x << '\n';
    return std::cout.good();
}
} // namespace
int main() {
    const auto& s = kernel_schedule();
    for (const auto& program : {s.sample, s.gauss})
        std::cerr << program.steps << ',' << program.jet_slots << ',' << program.scalar_slots
                  << '\n';
    std::cout << std::hexfloat;
    for (auto precision : {P1Precision::Binary64, P1Precision::TwoWord})
        for (double scale : {0x1p-100, 1., 0x1p100})
            for (double core : {0., 0.25})
                for (double side : {-1., 1.})
                    if (!check(precision, scale, core, side))
                        return 1;
    return std::cout.flush().good() ? 0 : 1;
}
