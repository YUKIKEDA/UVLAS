#pragma once
#include "pg_trace_test_support.hpp"
namespace pg_joint_panel {
using namespace pg_trace_test;
inline ExactRational exact(Fixture& f, const Q& x) {
    return rat(f, numerator(x), denominator(x));
}

inline PgPreparedPatch panel_at(const Q& length, const Q& thickness, const Q& x, const Q& z,
                                bool rib, core::Workspace& workspace, core::ResourcePlan& plan,
                                core::Index mesh = 1) {
    Fixture f(mesh);
    const auto zero = f.r("0"), width = exact(f, 5 * length), scale = f.r("1", "5");
    const ExactChartPolynomial flat;
    f.graph = take(PgGraph::prepare({zero, width, zero, flat, mesh, PgGraphConvention::Version1},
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
} // namespace pg_joint_panel
