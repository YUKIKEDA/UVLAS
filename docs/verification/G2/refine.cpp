#include "vibration.hpp"

#include <iostream>
#include <stdexcept>

int main() {
    using namespace uvlas;
    std::cout.precision(13);
    for (const int nx : {8, 12, 16, 20}) {
        Plate p{nx, 2 * nx, .5, 1., .05, 1e8, .25, 2700.};
        Points x = reference(p);
        for (Eigen::Index i = 0; i < x.rows(); i += 3)
            x(i, 2) += .1 * x(i, 1) * x(i, 1);
        p.geometry = x;
        for (const int order : {5, 6}) {
            const auto state = assemble(p, x, order);
            const auto result = vibration(p, state, 3);
            std::cout << nx << ' ' << order << ' ' << result.hz.transpose() << std::endl;
        }
    }
}
