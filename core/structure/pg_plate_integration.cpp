#include "structure/pg_plate_integration.hpp"

#include "numeric/owned_array.hpp"
#include "structure/pg_stiffness_detail.hpp"

namespace uvlas::structure::shell {
namespace {
using namespace stiffness_detail;
using Array = numeric::Array<Q>;
unsigned offset(unsigned i, unsigned j) {
    return (i + j) * (i + j + 1) / 2 + j;
}
Q mean(unsigned n) {
    return n % 2 == 0 ? Q(1, n + 1) : Q(0);
}
void exact(bool condition) {
    if (!condition)
        throw Code::PrecisionUnresolved;
}
// Dyadic open Chebyshev nodes. Only the integer abscissae enter the
// Lagrange weights and the proof; no accuracy claim depends on cos().
PlateAxis axis(unsigned n, Work& w) {
    storage<PgRuleNode>(w, n, 2);
    storage<Q>(w, n, 1);
    storage<Z>(w, 4 * Size{n} + 2, 1);
    PlateAxis result;
    result.nodes.reserve(n);
    numeric::Array<Z> nodes(n), p(n + 1), acc(n);
    const Z grid = Z(1) << 24;
    const Scalar pi = acos(Scalar(-1));
    Z common = 1;
    p[0] = 1;
    for (unsigned i = 0; i < n; ++i) {
        w.charge();
        const Scalar u = (1 - cos(pi * (2 * i + 1) / (2 * n))) / 2;
        const Z t = (u * 16777216 + Scalar(1) / 2).convert_to<Z>();
        exact(t > 0 && t < grid && (i == 0 || t > nodes[i - 1]));
        nodes[i] = t;
        for (unsigned j = i + 1; j > 0; --j) {
            p[j] = p[j - 1] - p[j] * t;
            inspect(p[j], w);
        }
        p[0] *= -t;
        inspect(p[0], w);
        common = lcm(common, Z(i + 1));
        inspect(common, w);
    }
    Z den = 1;
    for (unsigned i = 0; i < n; ++i) {
        // Integrate P(x)/(x-t_i) by synthetic division on the integer
        // grid. Its value at t_i is the Lagrange normalization P'(t_i).
        Z coefficient = 0, sum = 0, derivative = 0;
        for (unsigned j = n; j > 0; --j) {
            coefficient = p[j] + nodes[i] * coefficient;
            derivative = derivative * nodes[i] + coefficient;
            sum = sum * grid + coefficient * (common / j);
            inspect(sum, w);
            inspect(derivative, w);
        }
        exact(derivative != 0);
        if (derivative < 0) {
            sum = -sum;
            derivative = -derivative;
        }
        const Q weight(sum, Z(common * derivative));
        w.check(weight);
        exact(weight > 0);
        result.nodes.push_back({Q(nodes[i], grid), weight});
        den = lcm(den, denominator(weight));
        inspect(den, w);
    }
    // Re-evaluate every moment from the retained nodes and weights.
    for (const auto& x : result.nodes) {
        const Z t = numerator(x.x) * (grid / denominator(x.x));
        Z term = numerator(x.weight) * (den / denominator(x.weight));
        for (unsigned k = 0; k < n; ++k) {
            acc[k] += term;
            inspect(acc[k], w);
            if (k + 1 < n)
                term *= t;
        }
    }
    result.moments.reserve(n);
    for (unsigned k = 0; k < n; ++k) {
        const Q moment(acc[k], den);
        w.check(moment);
        exact(moment == Q(1, k + 1));
        result.moments.push_back(moment);
        if (k + 1 < n)
            den *= grid;
    }
    return result;
}
Q simplex(unsigned i, unsigned j) {
    Q x(1, (i + 1) * (i + 2));
    for (unsigned k = 1; k <= j; ++k)
        x *= Q(k, i + 2 + k);
    return x;
}
void duffy(PlateRule& r, unsigned degree, Work& w) {
    // x=u, y=(1-u)v, Jacobian 1-u. Forward differences give the
    // exact u^i (1-u)^(j+1) sum without expanding the tensor product.
    const unsigned count = offset(degree + 1, 0);
    storage<Q>(w, count + degree + 2, 1);
    r.triangle.resize(count);
    auto a = r.first.moments;
    for (unsigned j = 0; j <= degree; ++j) {
        for (unsigned i = 0; i + j <= degree; ++i) {
            a[i] -= a[i + 1];
            const Q value = a[i] * r.second.moments[j];
            w.check(value);
            exact(value == simplex(i, j));
            r.triangle[offset(i, j)] = value;
        }
    }
}
Array centered(const PlateAxis& a, Work& w) {
    storage<Q>(w, 2 * a.moments.size(), 1);
    Array out;
    out.reserve(a.moments.size());
    auto x = a.moments;
    for (std::size_t n = x.size(); n > 0; --n) {
        out.push_back(x.front());
        for (std::size_t i = 0; i + 1 < n; ++i) {
            x[i] = 2 * x[i + 1] - x[i];
            w.check(x[i]);
        }
    }
    return out;
}
void aggregate(PlateRule& rule, const PlateProof& proof, unsigned cells, Work& w) {
    const auto degree = proof.surface;
    const auto count = offset(degree + 1, 0);
    storage<Q>(w, count, 1);
    Array generating(count);
    for (const auto& volume : proof.volumes) {
        if (volume.lower != -1 || volume.upper != 1 || volume.cell_s >= cells ||
            volume.cell_t >= cells)
            throw Code::GeometryInvalid;
        // After the simplex check, the integral of X^i Y^j is the simplex
        // moment times [s^i t^j] product_v (1-X_v*s-Y_v*t)^(-1).
        // Each linear factor is applied once in ascending total degree.
        std::ranges::fill(generating, 0);
        generating[0] = 1;
        std::array<PgPoint, 3> local;
        for (unsigned v = 0; v < 3; ++v) {
            const auto& p = volume.vertices[v];
            auto& [x, y] = local[v];
            x = 2 * cells * p.s - (2 * volume.cell_s + 1);
            y = 2 * cells * p.t - (2 * volume.cell_t + 1);
            if (abs(x) > 1 || abs(y) > 1)
                throw Code::GeometryInvalid;
            for (unsigned n = 1; n <= degree; ++n) {
                for (unsigned i = 0; i <= n; ++i) {
                    const auto j = n - i;
                    auto& value = generating[offset(i, j)];
                    if (i > 0)
                        value += x * generating[offset(i - 1, j)];
                    if (j > 0)
                        value += y * generating[offset(i, j - 1)];
                    w.check(value);
                }
            }
        }
        const auto& [a, b, c] = local;
        const Q det = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
        if (det <= 0)
            throw Code::GeometryInvalid;
        const auto base = Size{volume.cell_s * cells + volume.cell_t} * count;
        for (unsigned k = 0; k < count; ++k) {
            auto& x = rule.cell[base + k];
            x += det * generating[k] * rule.triangle[k] / 4;
            w.check(x);
        }
    }
}
PlateRule prepare_rule(PlateRuleSpec spec, const PlateProof& proof, unsigned cells, Work& w) {
    PlateRule r;
    r.first = axis(spec.surface_degree + 2, w);
    r.second = axis(spec.surface_degree + 1, w);
    r.thickness = axis(spec.thickness_points, w);
    duffy(r, spec.surface_degree, w);
    r.depth = centered(r.thickness, w);
    r.edge = centered(r.second, w);
    storage<Q>(w, Size{cells} * cells * offset(proof.surface + 1, 0), 1);
    r.cell.resize(Size{cells} * cells * offset(proof.surface + 1, 0));
    aggregate(r, proof, cells, w);
    const auto product = [](Size n, Size m) {
        if (n != 0 && m > std::numeric_limits<Size>::max() / n)
            throw Code::ResourceExceeded;
        return n * m;
    };
    const auto side = product(r.second.nodes.size(), r.thickness.nodes.size());
    r.volume_points = product(proof.volumes.size(), product(side, r.first.nodes.size()));
    r.lateral_points = product(proof.lateral.size(), side);
    return r;
}
void compare(PlateProof& out, Work& w) {
    const auto check_pair = [&](const Q& x, const Q& y, const Q& z) {
        w.charge();
        out.primary_error = std::max(out.primary_error, Q(abs(x - z)));
        out.independent_error = std::max(out.independent_error, Q(abs(y - z)));
        out.rule_difference = std::max(out.rule_difference, Q(abs(x - y)));
    };
    const auto& a = out.primary;
    const auto& b = out.independent;
    const unsigned count = offset(out.surface + 1, 0);
    storage<Q>(w, count + out.depth + 1, 1);
    out.continuous_cell.resize(count);
    for (unsigned i = 0; i <= out.surface; ++i) {
        check_pair(a.edge[i], b.edge[i], mean(i));
        for (unsigned j = 0; i + j <= out.surface; ++j)
            out.continuous_cell[offset(i, j)] = mean(i) * mean(j);
    }
    for (std::size_t k = 0; k < a.cell.size(); ++k)
        check_pair(a.cell[k], b.cell[k], out.continuous_cell[k % count]);
    out.continuous_depth.reserve(out.depth + 1);
    for (unsigned k = 0; k <= out.depth; ++k) {
        out.continuous_depth.push_back(mean(k));
        check_pair(a.depth[k], b.depth[k], out.continuous_depth[k]);
    }
    exact(out.primary_error == 0 && out.independent_error == 0 && out.rule_difference == 0);
}
void verify_moments(const PlateProof& p, const Data& d, Work& w) {
    // Equality on the whole monomial envelope proves identical linear
    // functionals for any coefficients, including any trial or direction.
    // Check the sparse integer table actually consumed by PlateStiffness.
    for (std::size_t i = 0; i < d.pairs.size(); ++i) {
        const auto& row = d.moments[i];
        auto it = row.begin();
        for (std::size_t j = 0; j < d.pairs.size(); ++j) {
            w.charge();
            const auto [x, y, z] = plus(d.pairs[i], d.pairs[j]);
            exact(x + y <= p.surface && z <= p.depth);
            const auto& area = p.continuous_cell[offset(x, y)];
            const auto& depth = p.continuous_depth[z];
            if (area == 0 || depth == 0)
                continue;
            exact(it != row.end() && it->column == j &&
                  it->value * denominator(area) * denominator(depth) ==
                      d.common * numerator(area) * numerator(depth));
            ++it;
        }
        exact(it == row.end());
    }
}
} // namespace
numeric::Result<PlateIntegration>
PlateIntegration::prepare(const PlateTrial& trial, PlateRuleSpec primary, PlateRuleSpec independent,
                          unsigned bits, PlateLimits limits, PgTraceLimits certification,
                          const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{certification, stop};
        w.charge();
        if (primary.surface_degree == 0 || primary.thickness_points == 0 ||
            independent.surface_degree <= primary.surface_degree ||
            independent.thickness_points <= primary.thickness_points)
            throw Code::InvalidInput;
        // Triangular offsets use unsigned products through (degree+2)^2.
        if (independent.surface_degree > 65532 || independent.thickness_points > 65532)
            throw Code::ResourceExceeded;
        const auto& b = trial.patch.transform.basis();
        unsigned required = 0, depth = 0;
        for (const auto& col : b.basis)
            for (const auto& term : col) {
                w.charge();
                const auto& r = b.rows.at(term.column);
                const auto xy = r.power.first + r.power.second;
                const auto z = static_cast<unsigned>(r.field);
                // Mass and linear-in-depth end traction, then the fourth
                // powers of the in-plane and through-thickness gradients.
                required = std::max(required, 2 * xy);
                depth = std::max({depth, 2 * z, z + 1});
                if (xy) {
                    required = std::max(required, 4 * (xy - 1));
                    depth = std::max(depth, 4 * z);
                }
                if (z) {
                    required = std::max(required, 4 * xy);
                    depth = std::max(depth, 4 * (z - 1));
                }
            }
        exact(primary.surface_degree >= required && primary.thickness_points > depth);
        const auto& p = trial.patch.partition.data();
        if (p.volumes.empty() || p.mesh.layers.size() != 1)
            throw Code::Unsupported;
        const auto count = offset(primary.surface_degree + 1, 0);
        if (p.volumes.size() > w.cap.rows || p.lateral.size() > w.cap.rows ||
            p.cells.size() > w.cap.nonzeros / count)
            throw Code::ResourceExceeded;
        PlateProof proof;
        proof.chart = trial.chart.data().id;
        proof.partition = p.identity;
        proof.surface = primary.surface_degree;
        proof.depth = primary.thickness_points - 1;
        storage<PgVolumeTriangle>(w, p.volumes.size(), 11);
        storage<PgLateralFace>(w, p.lateral.size(), 8);
        proof.volumes = p.volumes;
        proof.lateral = p.lateral;
        auto op = PlateStiffness::prepare(trial, bits, limits, stop);
        if (!op)
            throw op.error();
        proof.primary = prepare_rule(primary, proof, 2 * b.graph.n, w);
        proof.independent = prepare_rule(independent, proof, 2 * b.graph.n, w);
        compare(proof, w);
        verify_moments(proof, *op->data_, w);
        w.charge(0);
        proof.bytes = w.bytes;
        proof.actions = w.actions;
        return PlateIntegration(std::move(*op), std::move(proof));
    });
}
} // namespace uvlas::structure::shell
