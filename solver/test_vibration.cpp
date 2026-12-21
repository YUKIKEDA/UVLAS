#include "vibration.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace uvlas;
void run(int nx, double compliance, const std::array<double, 3>& hz) {
    const int ny = 2 * nx;
    Plate p{nx, ny, .5, 1., .05, 1e8, .25, 2700.};
    Points x = reference(p);
    for (Eigen::Index i = 0; i < x.rows(); i += 3)
        x(i, 2) += .1 * x(i, 1) * x(i, 1);
    p.geometry = x;
    const auto state = assemble(p, x);
    Points load = Points::Zero(x.rows(), 3);
    for (int j = 0; j <= 2 * nx; ++j) {
        const int r = 3 * (j * (2 * ny + 1) + 2 * ny);
        load(r, 2) = (j == 0 || j == 2 * nx ? 1. : j % 2 ? 4. : 2.) / (6 * nx);
        load(r + 2, 2) = load(r, 2) / 3;
    }
    const auto u = correction(p, state, load);
    const double tip = u(3 * (nx * (2 * ny + 1) + 2 * ny), 2);
    // Odd part cancels the quadratic Green strain at the reference point.
    const auto plus = layer_stress(p, u, 0, 0, 0, 0, 0, 0);
    const auto minus = layer_stress(p, -u, 0, 0, 0, 0, 0, 0);
    const Eigen::Vector3d stress = (plus.global - minus.global).col(1) * .5;
    const Eigen::Vector3d expected =
        nx == 1   ? Eigen::Vector3d(0., -606.8046942545195, -87.14728091956461)
        : nx == 2 ? Eigen::Vector3d(-6.85632458057823, -184.05719555636182, 17.504608826741627)
                  : Eigen::Vector3d(-6.381205702191217, -27.73108944459868, 74.7238801207165);
    if (!((stress - expected).norm() < 1e-7 * expected.norm()))
        throw std::runtime_error("curved plate stress");
    const auto result = vibration(p, state, 3);
    std::cout.precision(13);
    std::cout << nx << " tip " << tip << " Hz " << result.hz.transpose() << '\n';
    if (!(std::abs(tip / compliance - 1) < 1e-7))
        throw std::runtime_error("curved plate compliance");
    for (int k = 0; k < 3; ++k)
        if (!(std::abs(result.hz[k] / hz[k] - 1) < 1e-7))
            throw std::runtime_error("curved plate frequency");
    const Eigen::Matrix3d gram = result.shape.transpose() * (mass(p) * result.shape);
    if (!gram.isApprox(Eigen::Matrix3d::Identity(), 1e-9))
        throw std::runtime_error("mass orthogonality");
    for (int i = 0; i <= 2 * nx; ++i)
        if (!result.shape.middleRows(9 * i * (2 * ny + 1), 9).isZero(0))
            throw std::runtime_error("clamped modal displacement");
    try {
        (void)vibration(p, state, 0);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("invalid mode count accepted");
}
} // namespace
int main() {
    // G2 2.2. Independent Hex27 values from docs/verification/G2/curved.json.
    run(1, .0005481242921340346, {1.7044669882202668, 7.3344020995502905, 13.751978906090075});
    run(2, .0006132470000170946, {1.5925814809376182, 6.796851310296453, 10.18739454434375});
    run(4, .0006257018726794203, {1.5720273353797953, 6.645620950557918, 9.650821060655817});
}
