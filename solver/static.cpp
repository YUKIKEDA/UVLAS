#include "static.hpp"

#include "aero.hpp"
#include "shell.hpp"
#include "transfer.hpp"

#include <Eigen/Geometry>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace uvlas {
namespace {
using Json = nlohmann::json;
using Vec = Eigen::Vector3d;
struct Step {
    Assembly structure;
    Points applied;
    double free_residual;
    double flow_residual;
};

Report fail(int code, const char* status, const std::string& message, int iterations = 0) {
    return {
        code,
        Json{{"code", code}, {"status", status}, {"message", message}, {"iterations", iterations}}
            .dump()};
}

Step evaluate(const Case& c, const Eigen::SparseMatrix<double>& h, const Points& x, const Points& u,
              const Vec& wind) {
    const Points grid = h * (x + u);
    const AeroGrid surface{grid, c.ax, c.ay};
    auto aero = aerodynamic(std::span<const AeroGrid>(&surface, 1), wind, c.rho, c.wake,
                            c.induced ? EdgeVelocity::IncludeInduction : EdgeVelocity::Prescribed);
    Points load = h.transpose() * aero.front().forces;
    auto structure = assemble_displacement(c.plate, u, c.order);
    Points balance = structure.internal - load;
    for (int i = 0; i <= 2 * c.plate.nx; ++i)
        balance.middleRows(3 * i * (2 * c.plate.ny + 1), 3).setZero();
    const auto norm = balance.cwiseAbs().maxCoeff();
    if (!std::isfinite(norm) || !std::isfinite(aero.front().residual))
        throw std::domain_error("nonfinite residual");
    return {std::move(structure), std::move(load), norm, aero.front().residual};
}

Json vector_value(const Vec& v) {
    if (!v.allFinite())
        throw std::domain_error("nonfinite observation");
    return Json::array({v.x(), v.y(), v.z()});
}

Report solution(const Case& c, const Points& x, const Points& u, const Step& state, int corrections,
                int rejected, double increment) {
    const Points q = x + u;
    Vec force = Vec::Zero(), reaction = Vec::Zero(), moment = Vec::Zero(), support = Vec::Zero();
    for (Eigen::Index i = 0; i < q.rows(); ++i) {
        const Vec position = q.row(i);
        const Vec load = state.applied.row(i);
        if (i % 3 == 0)
            force += load;
        moment += position.cross(load);
        if ((i / 3) % (2 * c.plate.ny + 1) == 0) {
            const Vec r = state.structure.internal.row(i) - state.applied.row(i);
            if (i % 3 == 0)
                reaction += r;
            support += position.cross(r);
        }
    }
    const auto tip = 3 * (c.plate.nx * (2 * c.plate.ny + 1) + 2 * c.plate.ny);
    Json out = {{"status", "ok"},
                {"code", 0},
                {"iterations", corrections},
                {"backtracks", rejected},
                {"tip_m", vector_value(u.row(tip))},
                {"force_N", vector_value(force)},
                {"reaction_N", vector_value(reaction)},
                {"moment_Nm", vector_value(moment)},
                {"support_Nm", vector_value(support)},
                {"force_residual_N", state.free_residual},
                {"flow_residual_m_s", state.flow_residual},
                {"correction_m", increment},
                {"energy_J", state.structure.energy},
                {"spacing", c.cosine ? "cosine" : "uniform"},
                {"edge_velocity", c.induced ? "induced" : "prescribed"}};
    return {0, out.dump()};
}

Report solve(const Case& c) {
    const auto& p = c.plate;
    const Points x = reference(p);
    const auto h = transfer(p, c.ax, c.ay, 0, c.cosine);
    const Vec wind = c.speed * Vec(std::cos(c.angle), 0, std::sin(c.angle));
    Points u = Points::Zero(x.rows(), 3);
    int rejected = 0;
    auto state = evaluate(c, h, x, u, wind);
    const double ftol = c.force_limit;
    const double vtol = c.speed_limit;
    const double xtol = c.displacement_limit;
    if (!std::isfinite(ftol + vtol + xtol))
        throw std::invalid_argument("invalid scales");
    for (int step = 0; step <= c.iterations; ++step) {
        if (state.flow_residual > vtol)
            return fail(3, "nonconverged", "nonpenetration residual", step);
        const Points delta = correction(p, state.structure, state.applied);
        const auto increment = delta.cwiseAbs().maxCoeff();
        if (state.free_residual <= ftol && increment <= xtol)
            return solution(c, x, u, state, step, rejected, increment);
        if (step == c.iterations)
            return fail(3, "nonconverged", "iteration limit", step);
        // Descent of the structural potential for the current fixed load.
        // Re-evaluate the coupled residual at each candidate before accepting.
        const auto slope =
            ((state.structure.internal - state.applied).array() * delta.array()).sum();
        const double work = (state.applied.array() * delta.array()).sum();
        bool accepted = false;
        for (double alpha = 1.; alpha >= 1. / 4096; alpha *= .5) {
            const Points trial = u + alpha * delta;
            try {
                auto next = evaluate(c, h, x, trial, wind);
                const double change = next.structure.energy - state.structure.energy - alpha * work;
                const bool descent = slope < 0 && change <= 1e-4 * alpha * slope;
                const bool improved =
                    next.free_residual < state.free_residual * (1. - 1e-4 * alpha);
                if (next.flow_residual <= vtol && (descent || improved)) {
                    state = std::move(next);
                    u = trial;
                    accepted = true;
                    break;
                }
            } catch (const std::domain_error&) {
                // A folded candidate does not mutate the last valid configuration.
            }
            ++rejected;
        }
        if (!accepted)
            return fail(3, "nonconverged", "line search exhausted", step);
    }
    throw std::logic_error("invalid iteration count");
}
} // namespace

Report run(const std::filesystem::path& path, bool cancel) {
    if (cancel)
        return fail(130, "cancelled", "cancelled before preparation");
    try {
        const auto c = read_case(path);
        try {
            return solve(c);
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::runtime_error& error) {
            return fail(3, "nonconverged", error.what());
        } catch (const std::domain_error& error) {
            return fail(3, "nonconverged", error.what());
        }
    } catch (const std::bad_alloc&) {
        return fail(5, "internal_error", "allocation failed");
    } catch (const std::exception& error) {
        return fail(2, "invalid_input", error.what());
    }
}
} // namespace uvlas
