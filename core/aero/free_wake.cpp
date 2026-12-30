#include "aero/free_wake.hpp"

#include "aero/p1_meter.hpp"
#include "aero/p1_vector.hpp"
#include "aero/unsteady_factor.hpp"

#include <algorithm>
#include <limits>
#include <new>
#include <stdexcept>

namespace uvlas::aero::detail {
namespace {
using namespace p1vector;
using Count = std::uint64_t;
using Ord = std::size_t;
using Vector = numeric::KrylovVector;
using Plane = std::span<const double>;
using numeric::Failure;
using p1::checked_add;
using p1::checked_product;

template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
P1Cost reserve(const UnsteadyInput& x, const FreeWakeLimits& l) {
    const auto& top = x.bound->topology();
    const auto n = top.input().faces.size(), m = x.positions.size(),
               attached = top.attached().size();
    const auto intervals =
        x.window ? x.window->intervals : checked_add(x.parent->material_epoch().value, 1);
    require(m == checked_product(attached, intervals) && n && m);
    require(m <= l.endpoint.growth.material_points && n <= l.endpoint.max_panels &&
                m <= std::numeric_limits<Ord>::max() / 3,
            Code::ResourceExceeded);
    const auto wake = checked_product(2, checked_product(top.trailing().size(), intervals));
    const auto endpoint_queries =
        checked_add(checked_add(checked_product(n, 4), top.input().edges.size()),
                    checked_product(2, checked_add(m, attached)));
    const auto product_queries = checked_add(checked_product(2, n), m);
    const auto evaluations = checked_add(1, checked_product(l.iterations, l.line_trials));
    const auto products = checked_product(l.iterations, l.krylov.actions);
    return take(plan_p1(top.facets().size(), wake,
                        checked_add(checked_product(endpoint_queries, evaluations),
                                    checked_product(product_queries, products))));
}
P1Enclosure encode(const Interval& x) {
    return p1::enclose(x, Interval(1), P1Precision::TwoWord, std::numeric_limits<double>::max());
}
double center(const Interval& x) {
    const auto v = encode(x);
    const auto y = std::ldexp(v.center.hi + v.center.lo, v.exponent);
    require(std::isfinite(y), Code::PrecisionUnresolved);
    return y;
}
double upper(const Interval& x) {
    const auto bound = absolute(x).high;
    if (bound.m == 0)
        return 0;
    double y = center(Interval{bound, bound});
    if (scalar(y).high < bound)
        y = std::nextafter(y, std::numeric_limits<double>::infinity());
    require(std::isfinite(y) && !(scalar(y).high < bound), Code::PrecisionUnresolved);
    return y;
}
WordPair pair(const Interval& x) {
    const auto w = encode(x);
    const WordPair value{std::ldexp(w.center.hi, w.exponent), std::ldexp(w.center.lo, w.exponent)};
    require(std::isfinite(value.hi) && std::isfinite(value.lo), Code::PrecisionUnresolved);
    return value;
}
double residual_scale(const TransportRow& r, const FreeWakeLimits& l) {
    return r.stencil == Stencil::Bdf2 ? l.endpoint.velocity_scale : l.length_scale;
}
double norm(const UnsteadySolution& state, const FreeWakeLimits& l) {
    double y = 0;
    for (const auto& r : state.candidate->rows())
        for (auto v : r.residual)
            y = std::max(y, upper(recover(v) / scalar(residual_scale(r, l))));
    return y;
}

struct Linear final : numeric::KrylovOperator {
    const UnsteadyInput& input;
    const UnsteadySolution& state;
    const endpoint::Factor& lu;
    const FreeWakeLimits& limits;
    P1Usage& usage;
    const std::span<const TransportRow> rows;
    const double scale;
    mutable unsigned products{};
    mutable std::vector<Interval> remainder;
    Linear(const UnsteadyInput& x, const UnsteadySolution& y, const endpoint::Factor& factor,
           const FreeWakeLimits& l, P1Usage& report)
        : input(x),
          state(y),
          lu(factor),
          limits(l),
          usage(report),
          rows(y.candidate->rows()),
          scale(center(Interval(2) * scalar(x.parent->model().step) / Interval(3))) {
        require(scale > 0, Code::PrecisionUnresolved);
    }
    numeric::Result<Vector> precondition(Plane x, const std::stop_token& stop) const override {
        if (stop.stop_requested())
            return std::unexpected(Failure(Code::Cancelled, "wake.scale"));
        Vector result(x.begin(), x.end());
        for (Ord i = 0; i < rows.size(); ++i)
            if (rows[i].stencil == Stencil::Bdf2)
                for (Ord k = 0; k < 3; ++k)
                    result[3 * i + k] *= scale;
        return result;
    }
    // Each nonzero plane consumes one independent transport JVP.
    std::vector<Interval> action(Plane x, std::stop_token stop) const {
        p1::check(stop);
        require(x.size() == 3 * rows.size());
        std::vector<Interval> result(x.size());
        if (std::ranges::all_of(x, [](double a) { return a == 0; }))
            return result;
        require(products < limits.krylov.actions, Code::ResourceExceeded);
        ++products;
        std::vector<MaterialPosition> dx;
        dx.reserve(rows.size());
        for (Ord i = 0; i < rows.size(); ++i) {
            Position p{};
            for (Ord k = 0; k < 3; ++k)
                p[k] = {x[3 * i + k], 0};
            dx.push_back({rows[i].id, p});
        }
        const auto y =
            endpoint::position_action(input, state, lu, dx, limits.endpoint, usage, stop);
        require(y.size() == rows.size());
        for (Ord i = 0; i < rows.size(); ++i)
            for (Ord k = 0; k < 3; ++k)
                result[3 * i + k] = recover(y[i][k]);
        return result;
    }
    numeric::Result<Vector> apply(Plane x, const std::stop_token& stop) const override try {
        const auto y = action(x, stop);
        Vector result(x.size());
        for (Ord i = 0; i < x.size(); ++i)
            result[i] = center(y[i]);
        return result;
    } catch (Code c) {
        return std::unexpected(Failure(c, "wake.product"));
    }
    numeric::Result<Vector> residual(Plane x, Plane low, const std::stop_token& stop) const override
        try {
        const auto a = action(x, stop), b = action(low, stop);
        Vector result(x.size());
        remainder.resize(x.size());
        for (Ord i = 0; i < x.size(); ++i) {
            const auto rhs = -recover(rows[i / 3].residual[i % 3]);
            auto& r = remainder[i];
            r = rhs - a[i] - b[i];
            result[i] = std::copysign(upper(r), center(r));
        }
        return result;
    } catch (Code c) {
        return std::unexpected(Failure(c, "wake.residual"));
    }
    // |b| alone lower-bounds the componentwise denominator. For rows
    // with tiny b, |A*x_masked| supplies an additional lower bound for
    // |A||x|, without dense assembly. Masks never increase |x_j|.
    double backward(const numeric::Correction& step, std::stop_token stop) const {
        std::vector<Interval> lower;
        lower.reserve(remainder.size());
        for (const auto& row : rows)
            for (auto v : row.residual)
                lower.push_back(absolute(recover(v)));
        auto measure = [&] {
            double worst = 0;
            for (Ord i = 0; i < lower.size(); ++i) {
                if (absolute(remainder[i]).high.m == 0)
                    continue;
                if (lower[i].low.m <= 0)
                    return std::numeric_limits<double>::infinity();
                worst = std::max(worst, upper(remainder[i] / lower[i]));
            }
            return worst;
        };
        auto error = measure();
        if (error <= limits.backward_relative)
            return error;
        Vector probe(step.value.size());
        for (Ord i = 0; i < probe.size(); ++i) {
            const auto m = absolute(scalar(WordPair{step.value[i], step.low[i]}));
            double a = center(Interval{m.low, m.low});
            if (m.low < scalar(a).high)
                a = std::nextafter(a, 0.);
            require(!(m.low < scalar(a).high), Code::PrecisionUnresolved);
            probe[i] = a;
        }
        const auto response = action(probe, stop);
        for (Ord i = 0; i < lower.size(); ++i)
            lower[i] = lower[i] + absolute(response[i]);
        error = measure();
        require(error <= limits.backward_relative, Code::LinearUnconverged);
        return error;
    }
};
struct Trial {
    UnsteadySolution state;
    endpoint::Factor factor;
    double residual;
};
} // namespace
numeric::Result<FluidSolution> solve_free_wake(const UnsteadyInput& seed,
                                               const FreeWakeLimits& limits,
                                               std::stop_token stop) noexcept try {
    p1::check(stop);
    require(seed.parent && seed.bound && seed.mapping);
    require(seed.parent->model().transport == Transport::Free, Code::Unsupported);
    require(seed.epoch.value == checked_add(seed.parent->epoch().value, 1), Code::StaleGeneration);
    for (auto d : {limits.length_scale, limits.residual_relative, limits.correction_relative,
                   limits.backward_relative, limits.endpoint.growth.birth_tolerance,
                   limits.endpoint.growth.history_tolerance})
        require(std::isfinite(d) && d > 0);
    require(limits.residual_relative <= 1e-10 && limits.correction_relative <= 1e-11 &&
            limits.backward_relative <= 1e-10 && limits.iterations > 0 && limits.iterations <= 30 &&
            limits.line_trials > 0 && limits.line_trials <= 12 && limits.krylov.restart > 0 &&
            limits.krylov.actions > 0);
    FluidSolution result{};
    result.usage.reservation = reserve(seed, limits);
    p1::admit(result.usage.reservation, limits.endpoint.growth.scatter.local.budget);
    auto evaluate = [&](const UnsteadyInput& x) -> numeric::Result<Trial> {
        p1::check(stop);
        Trial t{};
        auto y = endpoint::factor(x, limits.endpoint, stop, endpoint::Request::Value, t.factor);
        if (!y)
            return std::unexpected(y.error());
        p1::combine(result.usage, y->usage);
        t.residual = norm(*y, limits);
        t.state = std::move(*y);
        return t;
    };
    auto converged = [&](const Trial& t) {
        return t.state.candidate->transport_converged() && t.residual <= limits.residual_relative;
    };
    auto base = take(evaluate(seed));
    result.history.push_back({base.residual, 0, 0, 0, 0, 0, 0, 0});
    if (converged(base)) {
        result.endpoint = std::move(base.state);
        return result;
    }
    Vector scales;
    for (const auto& row : base.state.candidate->rows())
        scales.insert(scales.end(), 3, residual_scale(row, limits));
    for (unsigned iter = 0; iter < limits.iterations; ++iter) {
        p1::check(stop);
        const Linear op(seed, base.state, base.factor, limits, result.usage);
        // A first large correction can land exactly on the solution.
        // Confirm zero increment with the original residual before returning.
        const double target = base.residual == 0
                                  ? limits.residual_relative / 20
                                  : std::min(limits.residual_relative / 20,
                                             base.residual * limits.backward_relative / 50);
        require(target > 0, Code::PrecisionUnresolved);
        const auto step = take(numeric::gmres(op, scales, target, limits.krylov, stop));
        const auto backward = op.backward(step, stop);
        double change = 0;
        for (Ord i = 0; i < scales.size(); ++i)
            change = std::max(change, upper(scalar(WordPair{step.value[i], step.low[i]}) /
                                            scalar(limits.length_scale)));
        bool progress = false;
        double fraction = 1;
        for (unsigned line = 0; line < limits.line_trials; ++line, fraction *= .5) {
            p1::check(stop);
            std::vector<MaterialPosition> positions;
            positions.reserve(seed.positions.size());
            Ord i = 0;
            for (const auto& row : base.state.candidate->rows()) {
                Position next{};
                for (Ord k = 0; k < 3; ++k, ++i) {
                    const auto delta =
                        scalar(WordPair{step.value[i], step.low[i]}) * scalar(fraction);
                    next[k] = pair(scalar(row.position[k]) + delta);
                }
                positions.push_back({row.id, next});
            }
            auto input = seed;
            input.positions = positions;
            auto next = evaluate(input);
            if (!next) {
                if (next.error().code == Code::GeometryInvalid)
                    continue;
                throw next.error();
            }
            const bool done = converged(*next) && change <= limits.correction_relative && line == 0;
            if (!done && next->residual > (1. - 1e-4 * fraction) * base.residual)
                continue;
            result.history.push_back({next->residual, change * fraction, fraction,
                                      step.maximum_scaled, backward, step.actions, op.products,
                                      step.cycles});
            if (done) {
                p1::check(stop);
                result.endpoint = std::move(next->state);
                return result;
            }
            base = std::move(*next);
            progress = true;
            break;
        }
        if (!progress)
            throw Failure(Code::NonlinearUnconverged, "wake.line_search");
    }
    throw Failure(Code::NonlinearUnconverged, "wake.iterations");
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code c) {
    return std::unexpected(Failure(c, "wake.newton"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "wake.newton.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "wake.newton.size"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "wake.newton.arithmetic"));
}
} // namespace uvlas::aero::detail
