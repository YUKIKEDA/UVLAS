#include "structure/beam.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace uvlas::structure::beam;

template <typename T>
void read(T& values) {
    for (auto& x : values)
        std::cin >> x;
}

Frame read_frame() {
    Point p{}, theta{};
    read(p);
    read(theta);
    return {p, Rotation::exponential(theta).value()};
}
} // namespace
int main() {
    std::cin.exceptions(std::ios::badbit | std::ios::failbit);
    Rectangle rectangle{};
    rectangle.source = "A5-04 spar.json: practical-acceptance-web-trim.md";
    std::cin >> rectangle.width >> rectangle.height >> rectangle.density >> rectangle.young >>
        rectangle.poisson >> rectangle.shear_area_y >> rectangle.shear_area_z;
    const auto section = rectangular_section(rectangle).value();
    Vector<8> t{}, weights{};
    read(t);
    read(weights);
    Real total{};
    for (const auto& w : weights)
        total += w;
    std::cout << std::setprecision(32);
    for (unsigned i = 0; i < 16; ++i) {
        Real length{};
        std::cin >> length;
        const Nodes reference{read_frame(), read_frame()};
        const Nodes current{read_frame(), read_frame()};
        Increment v{}, a{};
        read(v);
        read(a);
        std::array<Station, 8> rule{};
        for (unsigned k = 0; k < 8; ++k)
            rule[k] = {length * t[k], length * weights[k] / total};
        const auto element = Element::prepare(reference, length, 1, section).value();
        const auto e = element.evaluate(current).value();
        const auto m = element.inertia(current, v, rule).value();
        std::cout << length * section.line_mass << ' ' << e.energy << ' ' << m.energy;
        for (unsigned j = 0; j < 12; ++j) {
            Real tangent{}, momentum{}, inertia{};
            for (unsigned k = 0; k < 12; ++k) {
                tangent += e.tangent[j][k] * v[k];
                momentum += m.mass[j][k] * v[k];
                inertia += m.mass[j][k] * a[k];
            }
            std::cout << ' ' << e.force[j] << ' ' << tangent << ' ' << momentum << ' ' << inertia
                      << ' ' << m.bias[j];
        }
        std::cout << '\n';
    }
}
