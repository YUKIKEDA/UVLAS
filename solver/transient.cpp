#include "transient.hpp"

#include "initial_flow.hpp"
#include "shell.hpp"
#include "transfer.hpp"

#include <Eigen/Geometry>

#include <algorithm>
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
    for (Index i = 0; i <= Index{2} * m.plate.nx; ++i)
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
                           const TransientLimits& limits, std::optional<Vec> convection) {
    validate(limits);
    if (!(density > 0) || !std::isfinite(density) || inputs.empty())
        throw std::invalid_argument("invalid dynamic initial state");
    auto model = std::make_shared<Model>();
    model->density = density;
    std::vector<DynamicWing> wings;
    std::vector<Surface> surface;
    surface.reserve(inputs.size());
    std::vector<MovingWing> views;
    double event = std::numeric_limits<double>::infinity();
    for (const auto& in : inputs) {
        if (!(in.drive.next_discontinuity > time))
            throw std::invalid_argument("invalid next event");
        event = std::min(event, in.drive.next_discontinuity);
        const auto& p = in.plate;
        model->mesh.push_back(
            {in.drive.id, p, in.nx, in.ny, reference(p), transfer(p, in.nx, in.ny), mass(p)});
        const auto& m = model->mesh.back();
        validate(m, in.drive);
        if (in.displacement.rows() != m.x.rows() || in.velocity.rows() != m.x.rows() ||
            in.inflow_rate.rows() != m.h.rows() || !in.displacement.allFinite() ||
            !in.velocity.allFinite() || !in.inflow_rate.allFinite())
            throw std::invalid_argument("invalid initial field");
        for (Index i = 0; i <= Index{2} * p.nx; ++i) {
            const Index start = 3 * i * (2 * p.ny + 1);
            if (!in.displacement.middleRows(start, 3).isZero(0) ||
                !in.velocity.middleRows(start, 3).isZero(0))
                throw std::invalid_argument("incompatible initial clamp");
        }
        wings.push_back({in.displacement, in.velocity, Points::Zero(m.x.rows(), 3), {}, {}, 0});
        surface.emplace_back(m, in.drive, wings.back());
        wings.back().support_velocity = in.drive.velocity;
        views.push_back(surface.back().view(m, in.drive));
        views.back().initial_strips = in.strips;
    }
    PrescribedWake wake(time, views);
    auto known = initial_flow(views, wake, convection.value_or(Vec::Zero()));
    for (std::size_t w = 0; w < inputs.size(); ++w) {
        if (wake.wings()[w].residual > limits.flow)
            throw std::runtime_error("initial flow residual");
        if (!convection && (!inputs[w].strips.empty() || !wake.wings()[w].bound.isZero(0)))
            throw std::invalid_argument("initial convection is required");
        known[w] += inputs[w].inflow_rate;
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
        if (done) {
            Transient result(model, std::move(wake), std::move(wings), iter + 1);
            result.next_discontinuity_ = event;
            return result;
        }
    }
    throw IterationLimit("inconsistent initial acceleration");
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
    double event = next_discontinuity_;
    if (time > event)
        throw std::invalid_argument("step crosses discontinuity or needs restart");
    for (const auto& d : drives) {
        if (!(d.next_discontinuity >= time))
            throw std::invalid_argument("skipped input discontinuity");
        event = std::min(event, d.next_discontinuity);
    }
    const double h = time - wake_.time();
    const Difference d(h, previous_step_);
    std::vector<DynamicWing> next;
    for (std::size_t w = 0; w < wings_.size(); ++w) {
        validate(model_->mesh[w], drives[w]);
        next.push_back({wings_[w].displacement + h * wings_[w].velocity, {}, {}, {}, {}, 0});
        next.back().support_velocity = drives[w].velocity;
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
            result.next_discontinuity_ = event;
            for (std::size_t w = 0; w < wings_.size(); ++w)
                result.previous_.push_back(
                    {wings_[w].displacement, wings_[w].velocity, wake_.wings()[w].bound});
            return result;
        }
    }
    throw IterationLimit("dynamic coupling did not converge");
}
// The integral of the pressure term over the jump is -rho*S*n*delta(Gamma).
// Bounded external and edge forces contribute no impulse. The geometry stays
// continuous while the support velocity and relative shell velocity may jump.
Transient Transient::restart(double time, std::span<const Drive> right,
                             std::span<const Points> inflow_rates, const Vec& convection,
                             const TransientLimits& limits, double impulse_tolerance) const {
    validate(limits);
    if (time != wake_.time() || right.size() != wings_.size() ||
        inflow_rates.size() != wings_.size() ||
        !(impulse_tolerance > 0 && std::isfinite(impulse_tolerance)) || !convection.allFinite())
        throw std::invalid_argument("invalid restart");
    std::vector<DynamicWing> next = wings_;
    for (std::size_t w = 0; w < right.size(); ++w) {
        const auto& m = model_->mesh[w];
        validate(m, right[w]);
        if (!(right[w].next_discontinuity > time) || inflow_rates[w].rows() != m.h.rows() ||
            !inflow_rates[w].allFinite())
            throw std::invalid_argument("invalid right hand data");
    }
    for (int iter = 0; iter < limits.iterations; ++iter) {
        std::vector<Surface> surface;
        surface.reserve(next.size());
        std::vector<MovingWing> views;
        for (std::size_t w = 0; w < next.size(); ++w) {
            const auto& m = model_->mesh[w];
            surface.emplace_back(m, right[w], next[w]);
            if (surface.back().grid != wake_.wings()[w].grid)
                throw std::invalid_argument("position jump at restart");
            views.push_back(surface.back().view(m, right[w]));
            views.back().initial_strips = wake_.wings()[w].strips;
        }
        const PrescribedWake now(time, views);
        bool done = true;
        for (std::size_t w = 0; w < next.size(); ++w) {
            const auto& m = model_->mesh[w];
            const auto& wing = now.wings()[w];
            if (wing.residual > limits.flow)
                throw std::runtime_error("jump flow residual");
            const Eigen::VectorXd jump = wing.bound - wake_.wings()[w].bound;
            Points impulse = Points::Zero(wing.grid.rows(), 3);
            const Index stride = 2 * m.ny + 1;
            for (Index p = 0; p < jump.size(); ++p) {
                const Index a = 2 * (p / m.ny) * stride + 2 * (p % m.ny);
                const Vec ac = wing.grid.row(a + 2 * stride + 2) - wing.grid.row(a);
                const Vec bd = wing.grid.row(a + 2) - wing.grid.row(a + 2 * stride);
                impulse.row(a + stride + 1) =
                    -.5 * model_->density * jump[p] * ac.cross(bd).transpose();
            }
            const Points rhs = m.h.transpose() * impulse;
            Points change = next[w].velocity - wings_[w].velocity;
            for (Index i = 0; i < change.rows(); i += 3)
                change.row(i) += (right[w].velocity - wings_[w].support_velocity).transpose();
            const Eigen::VectorXd mv =
                m.mass * Eigen::Map<const Eigen::VectorXd>(change.data(), change.size());
            Assembly system{Eigen::Map<const Points>(mv.data(), change.rows(), 3), m.mass};
            const Points delta = correction(m.plate, system, rhs);
            Points residual = system.internal - rhs;
            if (!residual.allFinite())
                throw std::domain_error("nonfinite momentum balance");
            for (int i = 0; i <= 2 * m.plate.nx; ++i)
                residual.middleRows(3 * i * (2 * m.plate.ny + 1), 3).setZero();
            if (residual.cwiseAbs().maxCoeff() > impulse_tolerance ||
                delta.cwiseAbs().maxCoeff() > limits.flow) {
                next[w].velocity += delta;
                done = false;
            }
        }
        if (done) {
            std::vector<InitialWing> inputs;
            for (std::size_t w = 0; w < next.size(); ++w) {
                const auto& m = model_->mesh[w];
                inputs.push_back({m.plate, m.nx, m.ny, right[w], next[w].displacement,
                                  next[w].velocity, inflow_rates[w], wake_.wings()[w].strips});
            }
            const int used = iter + 1;
            auto remaining = limits;
            remaining.iterations -= used;
            if (!remaining.iterations)
                throw IterationLimit("no iteration left for restart acceleration");
            auto result = start(time, model_->density, inputs, remaining, convection);
            result.iterations_ += used;
            if (next_discontinuity_ > time)
                result.next_discontinuity_ =
                    std::min(next_discontinuity_, result.next_discontinuity_);
            return result;
        }
    }
    throw IterationLimit("input jump did not converge");
}
} // namespace uvlas
