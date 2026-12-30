#include "structure/beam.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/zeta.hpp>

#include <algorithm>
#include <utility>

namespace uvlas::structure::beam {
namespace {
using numeric::Code;
using numeric::Failure;
template <class F>
auto guard(const F& f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "beam.storage"));
    } catch (...) {
        return std::unexpected(Failure(Code::PrecisionUnresolved, "beam.arithmetic"));
    }
}
void check(const Real& v) {
    if (!isfinite(v))
        throw Failure(Code::Nonfinite, "beam.scalar");
}
template <class T, std::size_t N>
void check(const std::array<T, N>& values) {
    for (const auto& x : values)
        check(x);
}

// Mixed derivative of a two-direction perturbation of a fixed anchor.
// All products retain the two cross terms, including geometric stiffness.
struct D {
    Real v{}, a{}, b{}, ab{};
    D() = default;
    D(const Real& x) : v(x) {}
    D(Real value, Real da, Real db, Real dab)
        : v(std::move(value)), a(std::move(da)), b(std::move(db)), ab(std::move(dab)) {}
};
D operator+(const D& x, const D& y) {
    return {x.v + y.v, x.a + y.a, x.b + y.b, x.ab + y.ab};
}
D operator-(const D& x) {
    return {-x.v, -x.a, -x.b, -x.ab};
}
D operator-(const D& x, const D& y) {
    return x + (-y);
}
D operator*(const D& x, const D& y) {
    return {x.v * y.v, x.a * y.v + x.v * y.a, x.b * y.v + x.v * y.b,
            x.ab * y.v + x.a * y.b + x.b * y.a + x.v * y.ab};
}
D apply(const D& x, const Real& v, const Real& first, const Real& second) {
    return {v, first * x.a, first * x.b, first * x.ab + second * x.a * x.b};
}
D operator/(const D& x, const D& y) {
    const Real r = 1 / y.v;
    return x * apply(y, r, -r * r, 2 * r * r * r);
}
D root(const D& x) {
    const auto r = sqrt(x.v);
    return apply(x, r, 1 / (2 * r), -1 / (4 * r * x.v));
}
D sine(const D& x) {
    return apply(x, sin(x.v), cos(x.v), -sin(x.v));
}
D cosine(const D& x) {
    return apply(x, cos(x.v), -sin(x.v), -cos(x.v));
}
D arctan(const D& x) {
    const Real r = 1 / (1 + x.v * x.v);
    return apply(x, atan(x.v), r, -2 * x.v * r * r);
}
using V = std::array<D, 3>;
using Q = std::array<D, 4>;
using T = std::array<D, 6>;
template <class S>
using Triple = std::array<S, 3>;
template <class S>
S dot(const Triple<S>& x, const Triple<S>& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}
template <class S>
Triple<S> cross(const Triple<S>& x, const Triple<S>& y) {
    return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
template <class S>
Triple<S> plus(const Triple<S>& x, const Triple<S>& y) {
    return {x[0] + y[0], x[1] + y[1], x[2] + y[2]};
}
template <class S>
Triple<S> scale(const S& k, const Triple<S>& x) {
    return {k * x[0], k * x[1], k * x[2]};
}
V vector(const Q& q) {
    return {q[1], q[2], q[3]};
}
Q conjugate(const Q& q) {
    return {q[0], -q[1], -q[2], -q[3]};
}
Q product(const Q& p, const Q& q) {
    const auto x = vector(p), y = vector(q);
    const auto v = plus(plus(scale(p[0], y), scale(q[0], x)), cross(x, y));
    return {p[0] * q[0] - dot(x, y), v[0], v[1], v[2]};
}
V rotate(const Q& q, const V& x) {
    const auto u = vector(q);
    return plus(x, scale(D(2), cross(u, plus(scale(q[0], x), cross(u, x)))));
}
struct Factors {
    D cosine_half, sinc_half, left, second;
};
// cos(t/2), sin(t/2)/t, (1-cos(t))/t^2, (t-sin(t))/t^3.
// Series in t^2 also differentiate at the identity.
Factors factors(const D& squared) {
    if (squared.v > Real("1e-6")) {
        const D t = root(squared), half = t / D(2);
        return {cosine(half), sine(half) / t, (D(1) - cosine(t)) / squared,
                (t - sine(t)) / (t * squared)};
    }
    Factors sum{D(1), D(Real(1) / 2), D(Real(1) / 2), D(Real(1) / 6)};
    auto term = sum;
    for (int k = 2; k <= 34; k += 2) {
        term.cosine_half = term.cosine_half * (-squared) / D(4 * k * (k - 1));
        term.sinc_half = term.sinc_half * (-squared) / D(4 * k * (k + 1));
        term.left = term.left * (-squared) / D((k + 1) * (k + 2));
        term.second = term.second * (-squared) / D((k + 2) * (k + 3));
        sum.cosine_half = sum.cosine_half + term.cosine_half;
        sum.sinc_half = sum.sinc_half + term.sinc_half;
        sum.left = sum.left + term.left;
        sum.second = sum.second + term.second;
        if (squared.v == 0 && k == 4)
            break;
    }
    return sum;
}
Q exponential(const V& angle, const Factors& c) {
    const auto v = scale(c.sinc_half, angle);
    return {c.cosine_half, v[0], v[1], v[2]};
}
struct Pose {
    V r;
    Q q;
};
Pose anchor(const Frame& f, const Increment& a, const Increment& b, std::size_t offset) {
    check(f.origin);
    V r{}, spin{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = offset + i;
        r[i] = {f.origin[i], a[j], b[j], 0};
        spin[i] = {0, a[j + 3], b[j + 3], 0};
    }
    // Exact second jet of the right-local quaternion update at zero.
    const Q delta{D(1) - dot(spin, spin) / D(8), spin[0] / D(2), spin[1] / D(2), spin[2] / D(2)};
    const auto& p = f.orientation.quaternion();
    return {r, product({p[0], p[1], p[2], p[3]}, delta)};
}
struct Screw {
    Pose start;
    V linear, angular;
};
Screw screw(const Nodes& nodes, const Increment& a, const Increment& b) {
    const auto first = anchor(nodes[0], a, b, 0), last = anchor(nodes[1], a, b, 6);
    auto q = product(conjugate(first.q), last.q);
    if (q[0].v < 0)
        for (auto& x : q)
            x = -x;
    if (q[0].v <= sin(Real("0.00005")))
        throw Failure(Code::ChartSingular, "beam.relative_log");
    const auto v = vector(q);
    const auto z = dot(v, v);
    D multiplier;
    if (z.v < Real("1e-6")) {
        // 2 atan(|v|/w)/|v|, including the mixed derivative at v=0.
        const auto r = -z / (q[0] * q[0]);
        D p(1), sum(1);
        for (int i = 1; i <= 18; ++i) {
            p = p * r;
            sum = sum + p / D(2 * i + 1);
            if (z.v == 0 && i == 2)
                break;
        }
        multiplier = D(2) * sum / q[0];
    } else {
        const auto n = root(z);
        multiplier = D(2) * arctan(n / q[0]) / n;
    }
    const V angle = scale(multiplier, v);
    const auto t = rotate(conjugate(first.q), plus(last.r, scale(D(-1), first.r)));
    const auto squared = dot(angle, angle);
    const auto f = factors(squared);
    // Invert I+A W+B W^2 without a difference of singular cotangents.
    const auto h = D(1) - f.second * squared;
    const auto c = (f.left * f.left - h * f.second) / (h * h + squared * f.left * f.left);
    const auto w = cross(angle, t);
    return {first, plus(plus(t, scale(D(Real(-1) / 2), w)), scale(c, cross(angle, w))), angle};
}
Pose sample(const Screw& screw_value, const Real& fraction, const Point& offset) {
    const auto omega = scale(D(fraction), screw_value.angular);
    const auto u = scale(D(fraction), screw_value.linear);
    const auto f = factors(dot(omega, omega));
    const auto w = cross(omega, u);
    auto r = plus(u, plus(scale(f.left, w), scale(f.second, cross(omega, w))));
    const auto q = product(screw_value.start.q, exponential(omega, f));
    r = plus(screw_value.start.r, rotate(screw_value.start.q, r));
    return {plus(r, rotate(q, {offset[0], offset[1], offset[2]})), q};
}
T strain(const Screw& s, const Real& length, const Section& section) {
    T result;
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = s.linear[i] / D(length);
        result[i + 3] = s.angular[i] / D(length);
    }
    for (const auto& x : result)
        check(x.v);
    const Real bound =
        result[0].v - abs(result[4].v) * section.half_z - abs(result[5].v) * section.half_y;
    check(bound);
    if (result[0].v <= 0)
        throw Failure(Code::GeometryInvalid, "beam.centreline");
    if (bound <= 0)
        throw Failure(Code::GeometryInvalid, "beam.tube_unproven");
    return result;
}
template <std::size_t N>
void positive(Matrix<N> a, bool semidefinite = false) {
    for (std::size_t j = 0; j < N; ++j) {
        const auto pivot = a[j][j];
        check(pivot);
        if (pivot < 0 || (pivot == 0 && !semidefinite))
            throw Failure(Code::InvalidInput, "beam.definiteness");
        for (std::size_t i = j + 1; i < N; ++i) {
            if (pivot == 0) {
                if (a[i][j] != 0)
                    throw Failure(Code::InvalidInput, "beam.triangle");
                continue;
            }
            for (std::size_t k = j + 1; k <= i; ++k)
                a[i][k] -= a[i][j] * a[k][j] / pivot;
        }
    }
}
void validate(Section& section) {
    check(section.stiffness);
    check(section.initial_strain);
    check(section.residual_energy);
    check(section.line_mass);
    check(section.inertia);
    check(section.centre);
    check(section.half_y);
    check(section.half_z);
    if (!section.free_warping)
        throw Failure(Code::Unsupported, "beam.warping");
    if (section.source.empty() || section.line_mass <= 0 || section.residual_energy < 0 ||
        section.half_y <= 0 || section.half_z <= 0)
        throw Failure(Code::InvalidInput, "beam.section");
    Matrix<6> scaled{};
    for (std::size_t i = 0; i < 6; ++i) {
        if (section.stiffness[i][i] <= 0)
            throw Failure(Code::InvalidInput, "beam.stiffness");
        for (std::size_t j = 0; j <= i; ++j) {
            auto& a = section.stiffness[i][j];
            auto& b = section.stiffness[j][i];
            const Real di = sqrt(section.stiffness[i][i]);
            const Real dj = sqrt(section.stiffness[j][j]);
            if (abs(a - b) / di / dj > Real("1e-12"))
                throw Failure(Code::InvalidInput, "beam.symmetry");
            // The symmetric part preserves the input quadratic energy.
            if (a != b) {
                a = a / 2 + b / 2;
                b = a;
            }
            scaled[i][j] = a / di / dj;
            check(scaled[i][j]);
        }
        scaled[i][i] -= Real("1e-12");
    }
    positive(scaled);
    const auto& inertia = section.inertia;
    const Real half = (inertia[0][0] + inertia[1][1] + inertia[2][2]) / 2;
    Matrix<3> covariance{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            if (inertia[i][j] != inertia[j][i])
                throw Failure(Code::InvalidInput, "beam.inertia_symmetry");
            covariance[i][j] = (i == j ? half : Real(0)) - inertia[i][j];
        }
    positive(inertia);
    positive(covariance, true);
}
Increment unit(std::size_t i) {
    Increment u{};
    u[i] = 1;
    return u;
}
Point multiply(const Matrix<3>& matrix, const Point& p) {
    return {dot(matrix[0], p), dot(matrix[1], p), dot(matrix[2], p)};
}
Point spin(const Q& q, bool second) {
    Q base{}, derivative{};
    for (std::size_t k = 0; k < 4; ++k) {
        base[k] = q[k].v;
        derivative[k] = second ? q[k].ab : q[k].a;
    }
    // For the same direction a=b, the vector part of conj(q') q' vanishes.
    const auto w = vector(product(conjugate(base), derivative));
    return {2 * w[0].v, 2 * w[1].v, 2 * w[2].v};
}
PointResponse station(const Nodes& nodes, const Real& fraction, const Point& offset,
                      const Increment& velocity) {
    PointResponse out{};
    const auto point = sample(screw(nodes, velocity, velocity), fraction, offset);
    out.angular_velocity = spin(point.q, false);
    out.angular_bias = spin(point.q, true);
    for (std::size_t i = 0; i < 3; ++i) {
        out.position[i] = point.r[i].v;
        out.velocity[i] = point.r[i].a;
        out.convective_acceleration[i] = point.r[i].ab;
        V e{};
        e[i] = Real(1);
        const auto axis = rotate(point.q, e);
        for (std::size_t j = 0; j < 3; ++j)
            out.rotation[j][i] = axis[j].v;
    }
    for (std::size_t i = 0; i < 12; ++i) {
        const auto column = sample(screw(nodes, unit(i), {}), fraction, offset);
        for (std::size_t j = 0; j < 3; ++j)
            out.translation[i][j] = column.r[j].a;
        out.spin[i] = spin(column.q, false);
    }
    check(out.position);
    check(out.velocity);
    check(out.angular_velocity);
    check(out.convective_acceleration);
    check(out.angular_bias);
    check(out.rotation);
    check(out.translation);
    check(out.spin);
    return out;
}
} // namespace

numeric::Result<Rotation> Rotation::exponential(const Point& angle) noexcept {
    return guard([&] {
        check(angle);
        V a{angle[0], angle[1], angle[2]};
        const auto q = beam::exponential(a, factors(dot(a, a)));
        Rotation result;
        for (std::size_t i = 0; i < 4; ++i)
            result.q_[i] = q[i].v;
        check(result.q_);
        const Real norm = q[0].v * q[0].v + q[1].v * q[1].v + q[2].v * q[2].v + q[3].v * q[3].v;
        if (abs(norm - 1) > Real("1e-75"))
            throw Failure(Code::PrecisionUnresolved, "beam.rotation");
        return result;
    });
}

numeric::Result<Section> rectangular_section(const Rectangle& r) noexcept {
    return guard([&] {
        for (const auto* v : {&r.width, &r.height, &r.density, &r.young, &r.poisson,
                              &r.shear_area_y, &r.shear_area_z})
            check(*v);
        if (r.width <= 0 || r.height <= 0 || r.density <= 0 || r.young <= 0 || r.poisson <= -1 ||
            r.poisson >= Real("0.5") || r.shear_area_y <= 0 || r.shear_area_z <= 0 ||
            r.source.empty())
            throw Failure(Code::InvalidInput, "beam.rectangle");
        const Real pi = boost::math::constants::pi<Real>();
        const Real a = std::max(r.width, r.height), b = std::min(r.width, r.height);
        // Sum the 1/n^5 tail analytically. The omitted odd exponential
        // terms beyond index n are bounded by 2 exp(-pi*(n+2))/(1-exp(-2pi)).
        Real series = boost::math::zeta(Real(5)) * 31 / 32;
        for (unsigned n = 1; n <= 61; n += 2) {
            const Real x = exp(-pi * n * a / b);
            series -= 2 * x / ((1 + x) * pow(Real(n), 5));
        }
        const Real j = a * b * b * b * (1 - 192 * b * series / (a * pow(pi, 5))) / 3;
        const Real g = r.young / (2 * (1 + r.poisson)), area = a * b;
        const Real iy = area * r.height * r.height / 12, iz = area * r.width * r.width / 12;
        Section out{};
        out.half_y = r.width / 2;
        out.half_z = r.height / 2;
        out.free_warping = true;
        out.source = r.source;
        out.line_mass = r.density * area;
        out.inertia[0][0] = r.density * (iy + iz);
        out.inertia[1][1] = r.density * iy;
        out.inertia[2][2] = r.density * iz;
        const Twist diagonal{r.young * area, g * r.shear_area_y, g * r.shear_area_z,
                             g * j,          r.young * iy,       r.young * iz};
        for (unsigned i = 0; i < 6; ++i)
            out.stiffness[i][i] = diagonal[i];
        validate(out);
        return out;
    });
}
numeric::Result<Real> arc_length(const Nodes& nodes) noexcept {
    return guard([&] {
        const auto s = screw(nodes, {}, {});
        const Real result = sqrt(dot(s.linear, s.linear).v);
        check(result);
        if (result <= 0)
            throw Failure(Code::GeometryInvalid, "beam.arc_length");
        return result;
    });
}
numeric::Result<Element> Element::prepare(const Nodes& ref, const Real& length,
                                          const Real& arc_scale, const Section& section) noexcept {
    return guard([&] {
        check(length);
        check(arc_scale);
        if (length <= 0 || arc_scale <= 0)
            throw Failure(Code::InvalidInput, "beam.coordinate");

        Element result;
        result.length_ = length;
        auto& sec = result.section_;
        sec = section;
        validate(sec);
        for (auto& row : sec.stiffness)
            for (auto& k : row)
                k /= arc_scale;
        for (auto& row : sec.inertia)
            for (auto& j : row)
                j *= arc_scale;
        sec.line_mass *= arc_scale;
        for (auto& x : sec.initial_strain)
            x *= arc_scale;
        sec.residual_energy *= arc_scale;
        validate(sec);
        const auto base = strain(screw(ref, {}, {}), length, sec);
        for (std::size_t i = 0; i < 6; ++i)
            result.reference_[i] = base[i].v;
        return result;
    });
}

numeric::Result<Elastic> Element::evaluate(const Nodes& nodes) const noexcept {
    return guard([&] {
        Elastic out{};
        const auto value = strain(screw(nodes, {}, {}), length_, section_);
        for (std::size_t k = 0; k < 6; ++k)
            out.strain[k] = value[k].v - reference_[k] - section_.initial_strain[k];
        out.energy = section_.residual_energy;
        for (std::size_t k = 0; k < 6; ++k) {
            for (std::size_t l = 0; l < 6; ++l)
                out.resultant[k] += section_.stiffness[k][l] * out.strain[l];
            out.energy += out.strain[k] * out.resultant[k] / 2;
        }
        out.energy *= length_;
        for (std::size_t i = 0; i < 12; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const auto jet = strain(screw(nodes, unit(i), unit(j)), length_, section_);
                Real mixed{};
                for (std::size_t k = 0; k < 6; ++k) {
                    if (i == j)
                        out.force[i] += length_ * jet[k].a * out.resultant[k];
                    mixed += jet[k].ab * out.resultant[k];
                    for (std::size_t l = 0; l < 6; ++l)
                        mixed += jet[k].a * section_.stiffness[k][l] * jet[l].b;
                }
                out.tangent[j][i] = out.tangent[i][j] = length_ * mixed;
            }
        check(out.strain);
        check(out.resultant);
        check(out.energy);
        check(out.force);
        check(out.tangent);
        return out;
    });
}

numeric::Result<PointResponse> Element::point(const Nodes& nodes, const Real& s, const Real& y,
                                              const Real& z,
                                              const Increment& velocity) const noexcept {
    return guard([&] {
        check(s);
        check(y);
        check(z);
        check(velocity);
        if (s < 0 || s > length_ || abs(y) > section_.half_y || abs(z) > section_.half_z)
            throw Failure(Code::InvalidInput, "beam.location");
        strain(screw(nodes, {}, {}), length_, section_);
        return station(nodes, s / length_, {0, y, z}, velocity);
    });
}
numeric::Result<PointResponse> Element::attachment(const Nodes& nodes, const Real& s,
                                                   const Point& eta,
                                                   const Increment& velocity) const noexcept {
    return guard([&] {
        check(s);
        check(eta);
        check(velocity);
        if (s < 0 || s > length_)
            throw Failure(Code::InvalidInput, "beam.attachment");
        strain(screw(nodes, {}, {}), length_, section_);
        return station(nodes, s / length_, eta, velocity);
    });
}
numeric::Result<Increment> PointResponse::pullback(const Point& force,
                                                   const Point& couple) const noexcept {
    return guard([&] {
        check(force);
        check(couple);
        Increment result{};
        for (std::size_t i = 0; i < 12; ++i)
            result[i] = dot(translation[i], force) + dot(spin[i], couple);
        check(result);
        return result;
    });
}
numeric::Result<Inertia> Element::inertia(const Nodes& nodes, const Increment& velocity,
                                          std::span<const Station> rule) const noexcept {
    return guard([&] {
        check(velocity);
        strain(screw(nodes, {}, {}), length_, section_);
        Inertia out{};
        Real total{};
        for (const auto& sample_point : rule) {
            const auto& s = sample_point.coordinate;
            const auto& weight = sample_point.weight;
            check(s);
            check(weight);
            if (s < 0 || s > length_ || weight <= 0)
                throw Failure(Code::InvalidInput, "beam.quadrature");
            total += weight;
            const auto p = station(nodes, s / length_, section_.centre, velocity);
            const auto& j = section_.inertia;
            const auto& m = section_.line_mass;
            const auto& w = p.angular_velocity;
            const auto torque = plus(multiply(j, p.angular_bias), cross(w, multiply(j, w)));
            out.energy += weight * (m * dot(p.velocity, p.velocity) + dot(w, multiply(j, w))) / 2;
            for (std::size_t i = 0; i < 12; ++i) {
                out.bias[i] += weight * (m * dot(p.translation[i], p.convective_acceleration) +
                                         dot(p.spin[i], torque));
                for (std::size_t k = 0; k <= i; ++k) {
                    out.mass[i][k] += weight * (m * dot(p.translation[i], p.translation[k]) +
                                                dot(p.spin[i], multiply(j, p.spin[k])));
                    out.mass[k][i] = out.mass[i][k];
                }
            }
        }
        if (abs(total - length_) > length_ * Real("1e-70"))
            throw Failure(Code::InvalidInput, "beam.weight_sum");
        check(out.energy);
        check(out.mass);
        check(out.bias);
        return out;
    });
}
} // namespace uvlas::structure::beam
