#include "structure/beam.hpp"

#include <iomanip>
#include <iostream>

namespace {
using namespace uvlas::structure::beam;
Frame read_frame() {
    Point origin{}, rotation{};
    for (auto& x : origin)
        std::cin >> x;
    for (auto& x : rotation)
        std::cin >> x;
    return {origin, Rotation::exponential(rotation).value()};
}
} // namespace

int main() {
    std::cin.exceptions(std::ios::badbit | std::ios::failbit);
    Rectangle section{};
    section.source = "A5-04 box.json, 16 by 5";
    std::cin >> section.width >> section.height >> section.density >> section.young >>
        section.poisson >> section.shear_area_y >> section.shear_area_z;
    const auto material = rectangular_section(section).value();
    std::cout << std::setprecision(32);
    for (unsigned i = 0; i < 16; ++i) {
        Real length{};
        std::cin >> length;
        const Nodes nodes{read_frame(), read_frame()};
        const auto beam = Element::prepare(nodes, length, 1, material).value();
        const auto response = beam.evaluate(nodes).value();
        if (response.energy != 0)
            return 1;
        for (auto x : response.force)
            if (x != 0)
                return 1;
        for (const auto& row : response.tangent) {
            for (const auto& x : row)
                std::cout << x << ' ';
            std::cout << '\n';
        }
    }
}
