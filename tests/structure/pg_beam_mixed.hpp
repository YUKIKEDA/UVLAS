#pragma once
#include <Eigen/Core>

#include <array>
#include <vector>
namespace pg_mixed {
using M = Eigen::MatrixXd;
using V = Eigen::VectorXd;
using Triple = Eigen::Vector3d;
using Rotation = Eigen::Matrix3d;
struct Term {
    unsigned i, j, k, cell;
    V values;
};
struct Model {
    std::vector<Term> basis;
    M trace, reference, arms;
    V translation, face, weights;
};
struct Rule {
    M gradients, values;
    V weights;
};
struct State {
    Triple p = Triple::Zero();
    Rotation rotation = Rotation::Identity();
    M displacements, multipliers;
};
struct Result {
    State state;
    V reaction, imbalance;
    Rotation geometric = Rotation::Zero();
    double residual, gap;
    int updates;
};
Rule prepare(const Model&);
void shell(const Rule&, const M&, M&, V&);
void beam(const Triple&, const Rotation&, M&, V&);
Result solve(const Model&, const Rule&, const Triple&, bool);
} // namespace pg_mixed
