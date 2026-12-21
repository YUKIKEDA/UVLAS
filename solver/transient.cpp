#include "transient.hpp"

#include "shell.hpp"
#include "transfer.hpp"

#include <Eigen/Geometry>

#include <cmath>
#include <stdexcept>
#include <utility>

namespace uvlas {
namespace {
using Vec = Eigen::Vector3d;
using Sparse = Eigen::SparseMatrix<double>;
using Index = Eigen::Index;

struct Mesh {
    std::size_t id;
    Plate plate;
    int nx, ny;
    Points x;
    Sparse h, mass;
};

void validate(const TransientLimits& limits) {
    if (limits.iterations <= 0)
        throw std::invalid_argument("invalid iteration count");
    for (const double x :
         {limits.force, limits.flow, limits.displacement, limits.acceleration, limits.flow_rate})
        if (!(x > 0 && std::isfinite(x)))
            throw std::invalid_argument("invalid transient tolerance");
}

void validate(const Mesh& m, const Drive& d) {
    if (m.id != d.id || d.gust.rows() != m.h.rows() || d.external.rows() != m.x.rows() ||
        !d.position.allFinite() || !d.velocity.allFinite() || !d.acceleration.allFinite() ||
        !d.wind.allFinite() || !d.gust.allFinite() || !d.external.allFinite())
        throw std::invalid_argument("invalid transient drive");
}

struct Surface {
    Points grid, velocity;
    Surface(const Mesh& m, const Drive& d, const DynamicWing& wing)
        : grid(m.h * (m.x + wing.displacement)), velocity(m.h * wing.velocity) {
        grid.rowwise() += d.position.transpose();
        velocity.rowwise() += d.velocity.transpose();
    }
    [[nodiscard]] MovingWing view(const Mesh& m, const Drive& d) const {
        return {m.id, {grid, m.nx, m.ny}, d.wind, d.gust, velocity};
    }
};

// At zero bound circulation and without wake, dA/dt * Gamma vanishes.
// Differentiate the oriented area to retain normal rotation at nonzero velocity.
Points initial_flow_rate(const Mesh& m, const InitialWing& input, const Surface& s,
                         const WingHistory& w) {
    Points rate = input.inflow_rate;
    const Index stride = 2 * m.ny + 1;
    for (Index i = 0; i < m.nx; ++i)
        for (Index j = 0; j < m.ny; ++j) {
            const Index a = 2 * i * stride + 2 * j, b = a + 2 * stride, c = b + 2, d = a + 2,
                        k = a + stride + 1;
            const Vec ac = s.grid.row(c) - s.grid.row(a), bd = s.grid.row(d) - s.grid.row(b);
            const Vec u = s.velocity.row(c) - s.velocity.row(a),
                      v = s.velocity.row(d) - s.velocity.row(b);
            const Vec area = ac.cross(bd), delta = u.cross(bd) + ac.cross(v),
                      normal = area.normalized();
            const Vec dn = (delta - normal * delta.dot(normal)) / area.norm();
            rate.row(k) += dn.dot(w.relative_flow.row(k)) * normal.transpose();
        }
    return rate;
}

// Mass or mass-shifted shell tangent preconditions the full coupled residual.
// Unknowns are acceleration at t0 and displacement at all subsequent steps.
Points update(const Mesh& m, const Drive& drive, DynamicWing& wing, double coefficient) {
    auto structure = assemble_displacement(m.plate, wing.displacement);
    Points absolute = wing.acceleration;
    for (Index i = 0; i < absolute.rows(); i += 3)
        absolute.row(i) += drive.acceleration.transpose();
    Eigen::Map<Eigen::VectorXd>(structure.internal.data(), absolute.size()) +=
        m.mass * Eigen::Map<const Eigen::VectorXd>(absolute.data(), absolute.size());
    if (coefficient == 0.)
        structure.tangent = m.mass;
    else
        structure.tangent += coefficient * coefficient * m.mass;
    structure.tangent.makeCompressed();
    const Points applied = drive.external + m.h.transpose() * wing.aerodynamic;
    Points residual = structure.internal - applied;
    if (!residual.allFinite())
        throw std::domain_error("nonfinite dynamic balance");
    for (Index i = 0; i <= 2 * m.plate.nx; ++i)
        residual.middleRows(3 * i * (2 * m.plate.ny + 1), 3).setZero();
    wing.residual = residual.cwiseAbs().maxCoeff();
    return correction(m.plate, structure, applied);
}

struct Difference {
    double current, previous;
    Difference(double h, double old) {
        // y' = current*(y_n-y_{n-1}) - previous*(y_{n-1}-y_{n-2}).
        if (!(h > 0) || !std::isfinite(h + old))
            throw std::invalid_argument("invalid time spacing");
        current = old > 0 ? 1 / h + 1 / (h + old) : 2 / h;
        previous = old > 0 ? (h / (h + old)) / old : 0;
        if (!std::isfinite(current * current) || !(current * current > 0) ||
            !std::isfinite(previous))
            throw std::invalid_argument("invalid time spacing");
    }
};
} // namespace

struct Transient::Model {
    double density{};
    std::vector<Mesh> mesh;
};

Transient::Transient(std::shared_ptr<const Model> model, PrescribedWake wake,
                     std::vector<DynamicWing> wings, int iterations)
    : model_(std::move(model)),
      wake_(std::move(wake)),
      wings_(std::move(wings)),
      iterations_(iterations) {}

Transient Transient::start(double time, double density, std::span<const InitialWing> inputs,
                           const TransientLimits& limits) {
    validate(limits);
    if (!(density > 0) || !std::isfinite(density) || inputs.empty())
        throw std::invalid_argument("invalid dynamic initial state");
    auto model = std::make_shared<Model>();
    model->density = density;
    std::vector<DynamicWing> wings;
    std::vector<Surface> surface;
    surface.reserve(inputs.size());
    std::vector<MovingWing> views;
    for (const auto& in : inputs) {
        const auto& p = in.plate;
        model->mesh.push_back(
            {in.drive.id, p, in.nx, in.ny, reference(p), transfer(p, in.nx, in.ny), mass(p)});
        const auto& m = model->mesh.back();
        validate(m, in.drive);
        if (in.displacement.rows() != m.x.rows() || in.velocity.rows() != m.x.rows() ||
            in.inflow_rate.rows() != m.h.rows() || !in.displacement.allFinite() ||
            !in.velocity.allFinite() || !in.inflow_rate.allFinite())
            throw std::invalid_argument("invalid initial field");
        for (Index i = 0; i <= 2 * p.nx; ++i) {
            const Index start = 3 * i * (2 * p.ny + 1);
            if (!in.displacement.middleRows(start, 3).isZero(0) ||
                !in.velocity.middleRows(start, 3).isZero(0))
                throw std::invalid_argument("incompatible initial clamp");
        }
        wings.push_back({in.displacement, in.velocity, Points::Zero(m.x.rows(), 3), {}, {}, 0});
        surface.emplace_back(m, in.drive, wings.back());
        views.push_back(surface.back().view(m, in.drive));
    }
    PrescribedWake wake(time, views);
    std::vector<Points> known;
    for (std::size_t w = 0; w < inputs.size(); ++w) {
        if (wake.wings()[w].residual > limits.flow)
            throw std::runtime_error("initial flow residual");
        if (!wake.wings()[w].bound.isZero(0))
            throw std::invalid_argument("initial circulation requires a compatible wake");
        known.push_back(initial_flow_rate(model->mesh[w], inputs[w], surface[w], wake.wings()[w]));
    }
    for (int iter = 0; iter < limits.iterations; ++iter) {
        views.clear();
        std::vector<Points> acceleration;
        acceleration.reserve(inputs.size());
        for (std::size_t w = 0; w < inputs.size(); ++w) {
            const auto& m = model->mesh[w];
            acceleration.emplace_back(m.h * wings[w].acceleration);
            acceleration.back().rowwise() += inputs[w].drive.acceleration.transpose();
            views.push_back(
                {m.id, {surface[w].grid, m.nx, m.ny}, Vec::Zero(), known[w], acceleration.back()});
        }
        const PrescribedWake differentiated(time, views);
        std::vector<Eigen::VectorXd> rates;
        for (const auto& w : differentiated.wings()) {
            if (w.residual > limits.flow_rate)
                throw std::runtime_error("initial flow derivative residual");
            rates.push_back(w.bound);
        }
        auto loads = wake.loads(density, rates);
        bool done = true;
        for (std::size_t w = 0; w < inputs.size(); ++w) {
            auto& state = wings[w];
            state.circulation_rate = std::move(rates[w]);
            state.aerodynamic = std::move(loads[w]);
            const Points delta = update(model->mesh[w], inputs[w].drive, state, 0.);
            if (state.residual > limits.force ||
                delta.cwiseAbs().maxCoeff() > limits.acceleration) {
                state.acceleration += delta;
                done = false;
            }
        }
        if (done)
            return Transient(model, std::move(wake), std::move(wings), iter + 1);
    }
    throw std::runtime_error("inconsistent initial acceleration");
}

Transient Transient::trial(double time, std::span<const Drive> drives, const Vec& convection,
                           const TransientLimits& limits, std::optional<double> retention) const {
    return trial_impl(time, drives, convection, limits, nullptr, retention);
}

Transient Transient::trial_free(double time, std::span<const Drive> drives, const FreeWake& model,
                                const TransientLimits& limits) const {
    return trial_impl(time, drives, Vec::Zero(), limits, &model, model.retention);
}

Transient Transient::trial_impl(double time, std::span<const Drive> drives, const Vec& convection,
                                const TransientLimits& limits, const FreeWake* free_wake,
                                std::optional<double> retention) const {
    validate(limits);
    if (retention && !(*retention > 0 && std::isfinite(*retention)))
        throw std::invalid_argument("invalid wake retention");
    if (drives.size() != wings_.size())
        throw std::invalid_argument("invalid drive count");
    const double h = time - wake_.time();
    const Difference d(h, previous_step_);
    std::vector<DynamicWing> next;
    for (std::size_t w = 0; w < wings_.size(); ++w) {
        validate(model_->mesh[w], drives[w]);
        next.push_back({wings_[w].displacement + h * wings_[w].velocity, {}, {}, {}, {}, 0});
    }
    for (int iter = 0; iter < limits.iterations; ++iter) {
        std::vector<Surface> surface;
        surface.reserve(next.size());
        std::vector<MovingWing> views;
        for (std::size_t w = 0; w < next.size(); ++w) {
            const auto& m = model_->mesh[w];
            const auto& old = wings_[w];
            auto& state = next[w];
            state.velocity = d.current * (state.displacement - old.displacement);
            if (previous_.empty())
                state.velocity -= old.velocity;
            else
                state.velocity -= d.previous * (old.displacement - previous_[w].displacement);
            state.acceleration = d.current * (state.velocity - old.velocity);
            if (previous_.empty())
                state.acceleration -= old.acceleration;
            else
                state.acceleration -= d.previous * (old.velocity - previous_[w].velocity);
            surface.emplace_back(m, drives[w], state);
            views.push_back(surface.back().view(m, drives[w]));
        }
        auto wake = free_wake ? wake_.trial_free(time, views, *free_wake)
                              : wake_.trial(time, views, convection);
        std::vector<Eigen::VectorXd> rates;
        for (std::size_t w = 0; w < next.size(); ++w) {
            const auto& old = wake_.wings()[w].bound;
            if (wake.wings()[w].residual > limits.flow)
                throw std::runtime_error("flow residual");
            rates.emplace_back(d.current * (wake.wings()[w].bound - old));
            if (previous_.empty())
                rates.back() -= wings_[w].circulation_rate;
            else
                rates.back() -= d.previous * (old - previous_[w].circulation);
        }
        auto loads = wake.loads(model_->density, rates);
        bool done = true;
        for (std::size_t w = 0; w < next.size(); ++w) {
            auto& state = next[w];
            state.circulation_rate = std::move(rates[w]);
            state.aerodynamic = std::move(loads[w]);
            const Points delta = update(model_->mesh[w], drives[w], state, d.current);
            if (state.residual > limits.force ||
                delta.cwiseAbs().maxCoeff() > limits.displacement) {
                state.displacement += delta;
                done = false;
            }
        }
        if (done) {
            auto accepted = retention ? std::move(wake).commit(*retention) : std::move(wake);
            Transient result(model_, std::move(accepted), std::move(next), iter + 1);
            result.previous_step_ = h;
            for (std::size_t w = 0; w < wings_.size(); ++w)
                result.previous_.push_back(
                    {wings_[w].displacement, wings_[w].velocity, wake_.wings()[w].bound});
            return result;
        }
    }
    throw std::runtime_error("dynamic coupling did not converge");
}
} // namespace uvlas
