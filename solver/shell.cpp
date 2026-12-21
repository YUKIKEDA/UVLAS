#include "shell.hpp"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace uvlas {
namespace {
using Matrix = Eigen::Matrix3d;
using Grad = Eigen::Matrix<double, 27, 3, Eigen::RowMajor>;
using Indices = std::array<int, 27>;
using Sparse = Eigen::SparseMatrix<double>;
using Entries = std::vector<Eigen::Triplet<double>>;

int rows(const Plate& p) {
    for (const double x : {p.chord, p.span, p.thickness, p.young, p.density})
        if (!(x > 0 && std::isfinite(x)))
            throw std::invalid_argument("invalid plate property");
    if (!(p.poisson > -1 && p.poisson < .5) || p.nx < 1 || p.ny < 1)
        throw std::invalid_argument("invalid plate mesh or Poisson ratio");
    // Sparse storage indices and the unsummed triplet count are signed int.
    if (p.nx > std::numeric_limits<int>::max() / 81 / 81 / p.ny)
        throw std::length_error("plate exceeds sparse index range");
    return 3 * (2 * p.nx + 1) * (2 * p.ny + 1);
}

template <class Visitor>
void elements(const Plate& p, Visitor visit) {
    for (int x = 0; x < p.nx; ++x)
        for (int y = 0; y < p.ny; ++y) {
            Indices ids{};
            std::size_t index = 0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k)
                        ids[index++] = 3 * ((2 * x + i) * (2 * p.ny + 1) + 2 * y + j) + k;
            visit(ids);
        }
}

struct Sample {
    double weight{};
    Eigen::Matrix<double, 27, 1> n{};
    Grad g{};
};
struct Node {
    double t, w;
};

std::vector<Sample> rule(const Plate& p, int order) {
    constexpr std::array five{
        Node{-.9061798459386640, .2369268850561891}, Node{-.5384693101056831, .47862867049936647},
        Node{0., .5688888888888889}, Node{.5384693101056831, .47862867049936647},
        Node{.9061798459386640, .2369268850561891}};
    constexpr std::array six{
        Node{-.932469514203152, .17132449237917035}, Node{-.6612093864662645, .3607615730481386},
        Node{-.2386191860831969, .4679139345726910}, Node{.2386191860831969, .4679139345726910},
        Node{.6612093864662645, .3607615730481386},  Node{.932469514203152, .17132449237917035}};
    if (order != 5 && order != 6)
        throw std::invalid_argument("plate quadrature order must be 5 or 6");
    const Node* points = order == 5 ? five.data() : six.data();
    const auto basis = [](double t) {
        return Eigen::Vector3d{t * (t - 1) / 2, 1 - t * t, t * (t + 1) / 2};
    };
    const auto derivative = [](double t) { return Eigen::Vector3d{t - .5, -2 * t, t + .5}; };
    const double dx = p.chord / p.nx, dy = p.span / p.ny, dz = p.thickness;
    std::vector<Sample> result;
    const auto count = static_cast<std::size_t>(order);
    result.reserve(count * count * count);
    for (int a = 0; a < order; ++a)
        for (int b = 0; b < order; ++b)
            for (int c = 0; c < order; ++c) {
                const auto [x, wx] = points[a];
                const auto [y, wy] = points[b];
                const auto [z, wz] = points[c];
                const auto u = basis(x), v = basis(y), du = derivative(x), dv = derivative(y);
                const Eigen::Vector3d h{1., z, z * z}, dh{0., 1., 2 * z};
                auto& s = result.emplace_back();
                s.weight = wx * wy * wz * dx * dy * dz / 8;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        for (int k = 0; k < 3; ++k) {
                            const int l = 9 * i + 3 * j + k;
                            s.n[l] = u[i] * v[j] * h[k];
                            s.g.row(l) << du[i] * v[j] * h[k] * 2 / dx,
                                u[i] * dv[j] * h[k] * 2 / dy, u[i] * v[j] * dh[k] * 2 / dz;
                        }
                if (!(s.weight > 0 && std::isfinite(s.weight)) || !s.g.allFinite())
                    throw std::domain_error("invalid plate Jacobian");
            }
    return result;
}

Sparse matrix(int n, const Entries& entries) {
    Sparse out(n, n);
    out.setFromTriplets(entries.begin(), entries.end());
    if (!out.coeffs().allFinite())
        throw std::domain_error("nonfinite plate matrix");
    return out;
}

void check_orientation(const Grad& initial, const Grad& displacement);
} // namespace

Points reference(const Plate& p) {
    Points q = Points::Zero(rows(p), 3);
    for (int i = 0; i <= 2 * p.nx; ++i)
        for (int j = 0; j <= 2 * p.ny; ++j) {
            const int n = 3 * (i * (2 * p.ny + 1) + j);
            q(n, 0) = p.chord * (static_cast<double>(i) / (2 * p.nx));
            q(n, 1) = p.span * (static_cast<double>(j) / (2 * p.ny));
            q(n + 1, 2) = p.thickness / 2;
        }
    return q;
}

Sparse mass(const Plate& p) {
    const int n = rows(p);
    Eigen::Matrix<double, 27, 27> local = Eigen::Matrix<double, 27, 27>::Zero();
    for (const auto& s : rule(p, 5))
        local.noalias() += p.density * s.weight * s.n * s.n.transpose();
    Entries entries;
    entries.reserve(static_cast<std::size_t>(p.nx) * static_cast<std::size_t>(p.ny) * 27 * 27 * 3);
    elements(p, [&](const Indices& ids) {
        for (std::size_t i = 0; i < 27; ++i)
            for (std::size_t j = 0; j < 27; ++j)
                for (int k = 0; k < 3; ++k)
                    entries.emplace_back(3 * ids[i] + k, 3 * ids[j] + k,
                                         local(static_cast<int>(i), static_cast<int>(j)));
    });
    return matrix(3 * n, entries);
}

Assembly assemble(const Plate& p, const Points& q) {
    return assemble(p, q, 5);
}

Assembly assemble(const Plate& p, const Points& q, int order) {
    if (q.rows() != rows(p))
        throw std::invalid_argument("invalid plate coordinates");
    return assemble_displacement(p, q - reference(p), order);
}

Assembly assemble_displacement(const Plate& p, const Points& u, int order) {
    const int n = rows(p);
    if (u.rows() != n || !u.allFinite())
        throw std::invalid_argument("invalid plate coordinates");
    const Points initial = reference(p);
    const auto samples = rule(p, order);
    const double mu = p.young / (2 * (1 + p.poisson));
    const double lambda = 2 * mu * p.poisson / (1 - 2 * p.poisson);
    Assembly out{Points::Zero(n, 3), {}, 0.};
    Entries entries;
    entries.reserve(static_cast<std::size_t>(p.nx) * static_cast<std::size_t>(p.ny) * 81 * 81);
    elements(p, [&](const Indices& ids) {
        Grad local, displacement;
        for (std::size_t i = 0; i < ids.size(); ++i) {
            local.row(static_cast<int>(i)) = initial.row(ids[i]);
            displacement.row(static_cast<int>(i)) = u.row(ids[i]);
        }
        check_orientation(local, displacement);
        Grad internal = Grad::Zero();
        Eigen::Matrix<double, 81, 81> k = Eigen::Matrix<double, 81, 81>::Zero();
        for (const auto& s : samples) {
            const Matrix du = displacement.transpose() * s.g;
            const Matrix f = Matrix::Identity() + du;
            if (!(f.determinant() > 0))
                throw std::domain_error("inverted plate");
            const Matrix e = (du + du.transpose() + du.transpose() * du) * .5;
            const Matrix stress = 2 * mu * e + lambda * e.trace() * Matrix::Identity();
            out.energy += .5 * s.weight * e.cwiseProduct(stress).sum();
            internal.noalias() += s.weight * s.g * (f * stress).transpose();
            const Grad h = s.g * f.transpose(), sg = s.g * stress;
            const Matrix metric = mu * f * f.transpose();
            for (Eigen::Index i = 0; i < 27; ++i)
                for (Eigen::Index j = 0; j <= i; ++j) {
                    Matrix block = lambda * h.row(i).transpose() * h.row(j) +
                                   mu * h.row(j).transpose() * h.row(i) +
                                   s.g.row(i).dot(s.g.row(j)) * metric;
                    block.diagonal().array() += sg.row(i).dot(s.g.row(j));
                    k.block<3, 3>(3 * i, 3 * j) += s.weight * block;
                }
        }
        for (std::size_t i = 0; i < ids.size(); ++i) {
            out.internal.row(ids[i]) += internal.row(static_cast<int>(i));
            for (std::size_t j = 0; j <= i; ++j)
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        const int r = 3 * ids[i] + a, c = 3 * ids[j] + b;
                        const double v =
                            k(3 * static_cast<int>(i) + a, 3 * static_cast<int>(j) + b);
                        entries.emplace_back(r, c, v);
                        if (i != j)
                            entries.emplace_back(c, r, v);
                    }
        }
    });
    if (!out.internal.allFinite() || !std::isfinite(out.energy))
        throw std::domain_error("nonfinite plate response");
    out.tangent = matrix(3 * n, entries);
    return out;
}

Points correction(const Plate& p, const Assembly& a, const Points& load) {
    const int n = rows(p);
    const int dofs = 3 * n;
    if (a.internal.rows() != n || load.rows() != n || a.tangent.rows() != dofs ||
        a.tangent.cols() != dofs || !a.tangent.isCompressed() || !load.allFinite() ||
        !a.internal.allFinite() || !a.tangent.coeffs().allFinite())
        throw std::invalid_argument("invalid plate system");
    Eigen::VectorXi free(3 * n);
    int count = 0;
    for (int i = 0; i < 3 * n; ++i)
        free[i] = i / 9 % (2 * p.ny + 1) == 0 ? -1 : count++;
    Entries entries;
    entries.reserve(static_cast<std::size_t>(a.tangent.nonZeros()));
    for (int c = 0; c < 3 * n; ++c)
        if (free[c] >= 0)
            for (Sparse::InnerIterator it(a.tangent, c); it; ++it)
                if (free[it.row()] >= 0)
                    entries.emplace_back(free[it.row()], free[c], it.value());
    const auto reduced = matrix(count, entries);
    Eigen::VectorXd rhs(count);
    for (int i = 0; i < 3 * n; ++i)
        if (free[i] >= 0)
            rhs[free[i]] = load.data()[i] - a.internal.data()[i];
    if (!rhs.allFinite())
        throw std::domain_error("nonfinite plate residual");
    const Eigen::SimplicialLDLT<Sparse> factor(reduced);
    if (factor.info() != Eigen::Success)
        throw std::runtime_error("singular plate tangent");
    const Eigen::VectorXd x = factor.solve(rhs);
    if (factor.info() != Eigen::Success || !x.allFinite())
        throw std::runtime_error("plate solve failed");
    Points out = Points::Zero(n, 3);
    for (int i = 0; i < 3 * n; ++i)
        if (free[i] >= 0)
            out.data()[i] = x[free[i]];
    return out;
}
namespace {

// A coefficient hull encloses every Bernstein coefficient of a product:
// multiplication in the Bernstein basis is a convex combination of pairwise
// products. Enclose the six determinant terms separately, subdividing only
// when their combined lower bound is inconclusive.
struct Range {
    double lo{}, hi{};
};
Range outward(double lo, double hi) {
    constexpr double inf = std::numeric_limits<double>::infinity();
    if (!std::isfinite(lo) || !std::isfinite(hi))
        throw std::domain_error("nonfinite plate map");
    return {std::nextafter(lo, -inf), std::nextafter(hi, inf)};
}
Range operator+(Range a, Range b) {
    return outward(a.lo + b.lo, a.hi + b.hi);
}
Range operator-(Range a, Range b) {
    return outward(a.lo - b.hi, a.hi - b.lo);
}
Range operator*(Range a, Range b) {
    const auto bounds = std::minmax({a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi});
    return outward(bounds.first, bounds.second);
}
Range midpoint(Range a, Range b) {
    return (a + b) * Range{.5, .5};
}

using Column = std::array<Range, 3>;
using Net = std::array<Column, 27>;
using Jacobian = std::array<Column, 3>;
constexpr std::array<std::size_t, 3> strides{9, 3, 1};
Range determinant(const Jacobian& m) {
    Range sum{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        sum = sum + m[0][i] * (m[1][j] * m[2][k] - m[1][k] * m[2][j]);
    }
    return sum;
}

void certify(const Net& control, unsigned level, unsigned& visited) {
    Jacobian bounds{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto step = strides[axis];
        for (std::size_t i = 0; i < control.size(); ++i) {
            if (i / step % 3 == 2)
                continue;
            for (std::size_t j = 0; j < 3; ++j) {
                // Omit the common positive factor 2 in each derivative.
                const auto d = control[i + step][j] - control[i][j];
                auto& v = bounds[axis][j];
                if (i == 0)
                    v = d;
                else
                    v = {std::min(v.lo, d.lo), std::max(v.hi, d.hi)};
            }
        }
    }
    if (determinant(bounds).lo > 0)
        return;
    for (std::size_t i = 0; i < control.size(); ++i) {
        if (i / 9 == 1 || i / 3 % 3 == 1 || i % 3 == 1)
            continue;
        Jacobian corner{};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto step = strides[axis];
            const auto begin = i / step % 3 == 0 ? i : i - step;
            for (std::size_t j = 0; j < 3; ++j)
                corner[axis][j] = control[begin + step][j] - control[begin][j];
        }
        if (determinant(corner).hi <= 0)
            throw std::domain_error("inverted plate map");
    }
    if (level >= 24 || ++visited > 4096)
        throw std::runtime_error("plate orientation unresolved");
    Net left = control, right = control;
    const auto step = strides[level % 3];
    for (std::size_t i = 0; i < control.size(); ++i) {
        if (i / step % 3 != 0)
            continue;
        for (std::size_t j = 0; j < 3; ++j) {
            const auto a = midpoint(control[i][j], control[i + step][j]);
            const auto b = midpoint(control[i + step][j], control[i + 2 * step][j]);
            left[i + step][j] = a;
            right[i + step][j] = b;
            left[i + 2 * step][j] = right[i][j] = midpoint(a, b);
        }
    }
    certify(left, level + 1, visited);
    certify(right, level + 1, visited);
}

void check_orientation(const Grad& initial, const Grad& displacement) {
    Net control{};
    for (std::size_t i = 0; i < control.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const auto x = initial(static_cast<int>(i), static_cast<int>(j));
            const auto u = displacement(static_cast<int>(i), static_cast<int>(j));
            control[i][j] = Range{x, x} + Range{u, u};
        }
    for (const auto step : strides) {
        for (std::size_t i = 0; i < control.size(); ++i) {
            if (i / step % 3 != 0)
                continue;
            for (std::size_t j = 0; j < 3; ++j) {
                const auto a = control[i][j], b = control[i + step][j],
                           c = control[i + 2 * step][j];
                if (step == 1) {
                    // Thickness uses monomials 1, z, z^2 on [-1,1].
                    control[i][j] = a - b + c;
                    control[i + step][j] = a - c;
                    control[i + 2 * step][j] = a + b + c;
                } else {
                    // Surface directions use samples at -1, 0, 1.
                    control[i + step][j] = b + b - midpoint(a, c);
                }
            }
        }
    }
    unsigned visited = 0;
    certify(control, 0, visited);
}
} // namespace
} // namespace uvlas
