#include "structure/pg_dynamics.hpp"

#include "structure/pg_plate_detail.hpp"
#include "structure/pg_stiffness.hpp"

#include <array>
#include <utility>

namespace uvlas::structure::shell {
namespace {
using namespace chart_detail;
using namespace plate_detail;
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
// B maps unconditioned coefficients to cell polynomials. Apply
// rho T^T B^T S G S B T, where S maps P,C to z/L, z^2/(2 L^2)
// on the normalized cell, and G contains its tensor product moments.
Q moment(const PgRow& x, const PgRow& y, const std::array<Q, 3>& scales) {
    const auto a = static_cast<unsigned>(x.field), b = static_cast<unsigned>(y.field);
    const auto i = x.power.first + y.power.first, j = x.power.second + y.power.second, k = a + b;
    if ((i | j | k) % 2 != 0)
        return 0;
    return scales.at(a) * scales.at(b) / (i + 1) / (j + 1) / (k + 1);
}
// A material start can have a very wide common mass-solve denominator.
// Factor it out of the linear map so the inner sums need only the small
// rational denominators of the basis, transform and cell moments.
PlateInteger shared_denominator(PgChartInput x, Work& w) {
    // Avoid an LCM pass for short inputs, in particular the GMRES directions.
    w.charge(x.values.size());
    const auto wide = [](const PgTriple& row) {
        return std::ranges::any_of(
            row, [](const Q& q) { return boost::multiprecision::msb(denominator(q)) >= 1024; });
    };
    if (std::ranges::none_of(x.values, wide))
        return 1;
    PlateInteger common = 1;
    for (const auto& row : x.values)
        for (const auto& q : row) {
            w.charge();
            const auto d = denominator(q);
            if (d == 1 || d == common || common % d == 0)
                continue;
            const PlateInteger factor = d / boost::multiprecision::gcd(common, d);
            if (Size{boost::multiprecision::msb(common)} + boost::multiprecision::msb(factor) + 1 >=
                w.cap.integer_bits)
                return 1;
            common *= factor;
        }
    return common;
}
struct DirectMass {};
PgValues mass_kernel(const PlateTrial& p, const Q& density, PgChartInput x, Work& w,
                     const Dimensions& d, const PlateInteger& common) {
    const auto& t = p.patch.transform;
    const auto& b = t.basis();
    const auto n = b.basis.size(), m = b.rows.size();
    const auto cells = d.cells * d.cells;
    storage<std::size_t>(w, cells);
    storage<std::size_t>(w, m);
    storage<PgTriple>(w, 3 * n, 3);
    storage<PgTriple>(w, m, 3);
    storage<PgTriple>(w, m, 3);
    PgValues unscaled(n), weighted(n), out(n), field(m), integral(m);
    // Reuse the output buffer until the last transform. Multiplication
    // by the common denominator is an exact integer quotient per entry.
    std::span<const PgTriple> input = x.values;
    const Size shift = boost::multiprecision::msb(common);
    if (shift) {
        for (std::size_t i = 0; i < n; ++i)
            for (unsigned k = 0; k < 3; ++k) {
                w.charge();
                const auto& q = x.values[i][k];
                out[i][k] = numerator(q) * (common / denominator(q));
                if (out[i][k] != 0 &&
                    boost::multiprecision::msb(abs(numerator(out[i][k]))) >= w.cap.integer_bits)
                    throw DirectMass{};
            }
        input = out;
    }
    const auto accumulate = [&](PgTriple& y, const PgTriple& a, const Q& v) {
        if (!shift)
            return add(y, a, v, w);
        w.check(v);
        for (unsigned k = 0; k < 3; ++k) {
            auto& q = y[k];
            q += v * a[k];
            w.charge();
            // The physical numerator divides the scaled numerator. Its
            // denominator divides denominator(q) * common. Only reduce
            // when the latter upper bound straddles the width limit.
            if (q != 0 && boost::multiprecision::msb(abs(numerator(q))) >= w.cap.integer_bits)
                throw DirectMass{};
            if (boost::multiprecision::msb(denominator(q)) + shift + 1 >= w.cap.integer_bits)
                w.check(Q(numerator(q), denominator(q) * common));
        }
    };
    transform(
        t, [&](unsigned i, unsigned j, const Q& v) { accumulate(unscaled[i], input[j], v); }, w);
    if (shift)
        std::ranges::fill(out, PgTriple{});
    for (std::size_t i = 0; i < n; ++i)
        for (const auto& term : b.basis[i])
            accumulate(field.at(term.column), unscaled[i], term.weight);
    const Q z = d.half[2] / p.patch.frame.length;
    const std::array<Q, 3> scales{1, z, z * z / 2};
    for (const auto& scale : scales)
        w.check(scale);
    const Q factor = density * d.volume;
    w.check(factor);
    std::vector<std::size_t> head(cells, m), next(m);
    for (std::size_t i = 0; i < m; ++i) {
        w.charge();
        const auto& r = b.rows[i];
        auto& start = head.at(r.s * d.cells + r.t);
        next[i] = start;
        start = i;
    }
    for (auto start : head)
        for (auto j = start; j != m; j = next[j]) {
            w.charge();
            if (field[j] == PgTriple{})
                continue;
            for (auto i = start; i != m; i = next[i]) {
                w.charge();
                const auto v = moment(b.rows[i], b.rows[j], scales);
                if (v != 0)
                    accumulate(integral[i], field[j], v * factor);
            }
        }
    for (std::size_t i = 0; i < n; ++i)
        for (const auto& term : b.basis[i])
            accumulate(weighted[i], integral.at(term.column), term.weight);
    transform(
        t, [&](unsigned i, unsigned j, const Q& v) { accumulate(out[j], weighted[i], v); }, w);
    if (shift)
        for (auto& row : out)
            for (auto& q : row) {
                if (q != 0)
                    q = Q(numerator(q), denominator(q) * common);
                w.check(q);
            }
    return out;
}
PgValues mass(const PlateTrial& p, const Q& density, PgChartInput x, Work& w) {
    const auto d = dimensions(p, w);
    w.check(density);
    if (density <= 0)
        throw Code::InvalidInput;
    validate(x, p.chart.data().id, p.patch.transform.basis().basis.size(), w);
    const auto common = shared_denominator(x, w);
    if (common != 1) {
        Work scaled = w;
        try {
            auto result = mass_kernel(p, density, x, scaled, d, common);
            w.actions = scaled.actions;
            w.bytes = scaled.bytes;
            return result;
        } catch (const DirectMass&) {
            // A scaled numerator did not fit. Charge the work, then
            // retry without factoring out the denominator.
            w.actions = scaled.actions;
        }
    }
    return mass_kernel(p, density, x, w, d, 1);
}
struct Step {
    const DynamicPlate& model;
    const Q& time;
    PlateLimits limits;
    Work& w;
    const PgSparseChart& chart;
    const PgTraceId& id;
    std::size_t n, free_count;
    Step(const DynamicPlate& p, const Q& at, PlateLimits cap, Work& work)
        : model(p),
          time(at),
          limits(cap),
          w(work),
          chart(p.trial.chart),
          id(chart.data().id),
          n(chart.equations().data().columns),
          free_count(chart.data().free_columns.size()) {
        w.check(time);
        w.check(p.step);
        w.check(p.density);
        if (p.step <= 0 || p.density <= 0)
            throw Code::InvalidInput;
    }
    void compatible(PgChartInput v) const {
        validate(v, id, n, w);
        const auto& g = chart.equations().data();
        for (std::size_t i = 0; i < g.original.size(); ++i)
            if (product(g, i, v.values, w) != PgTriple{})
                throw Failure(Code::InvalidInput, "pg.dynamics.constraint");
    }
    void check(const PlateHistory& h, bool parent) const {
        w.check(h.time);
        if (h.time != time - (parent ? 1 : 2) * model.step ||
            (h.origin != PlateOrigin::Physical && (parent || h.origin != PlateOrigin::Taylor)))
            throw Failure(Code::InvalidInput, "pg.dynamics.stencil");
        validate({h.id, h.position}, id, free_count, w);
        compatible({h.id, h.velocity});
    }
    PlateHistory endpoint(PlateEndpoint x) const {
        validate(x.position, id, free_count, w);
        validate(x.load, id, n, w);
        storage<PgTriple>(w, free_count, 3);
        return {id, time, PgValues(x.position.values.begin(), x.position.values.end()),
                take(chart.tangent(x.velocity, limits.chart, w.stop)), PlateOrigin::Physical};
    }
    DynamicBalance balance(PgValues acceleration, PgValues internal, PgChartInput load) const {
        DynamicBalance out;
        compatible({id, acceleration});
        out.acceleration = std::move(acceleration);
        out.inertia = mass(model.trial, model.density, {id, out.acceleration}, w);
        out.original = std::move(internal);
        for (std::size_t i = 0; i < n; ++i) {
            add(out.original[i], out.inertia[i], 1, w);
            add(out.original[i], load.values[i], -1, w);
        }
        auto reactions = take(chart.reactions({id, out.original}, limits.chart, w.stop));
        out.dual = std::move(reactions.dual);
        out.support = std::move(reactions.support);
        // Certify f = C^T lambda + R^T (J^T f) on every original
        // Cartesian component, including the eliminated support columns.
        for (const auto& pivot : chart.data().pivots) {
            w.charge();
            if (out.original[pivot.column] != out.support[pivot.column])
                throw Failure(Code::PrecisionUnresolved, "pg.dynamics.pivot");
        }
        for (std::size_t i = 0; i < free_count; ++i) {
            const auto column = chart.data().free_columns[i];
            auto total = out.support[column];
            add(total, out.dual.free_force[i], 1, w);
            if (out.original[column] != total)
                throw Failure(Code::PrecisionUnresolved, "pg.dynamics.dual");
        }
        return out;
    }
    PgValues differentiate(const PgValues& now, const std::optional<PlateStencil>& history,
                           PgValues PlateHistory::* member) const {
        storage<PgTriple>(w, now.size(), 3);
        PgValues out(now.size());
        const Q c = 1 / (2 * model.step);
        for (std::size_t i = 0; i < now.size(); ++i) {
            add(out[i], now[i], 3 * c, w);
            if (history) {
                add(out[i], (history->parent.*member)[i], -4 * c, w);
                add(out[i], (history->earlier.*member)[i], c, w);
            }
        }
        return out;
    }
    DynamicAction action(PlateEndpoint x, const std::optional<PlateStencil>& history, PgValues q,
                         PgValues f) const {
        auto h = endpoint(x);
        auto k = differentiate(h.position, history, &PlateHistory::position);
        for (std::size_t i = 0; i < k.size(); ++i)
            add(k[i], x.velocity.values[i], -1, w);
        auto a = differentiate(h.velocity, history, &PlateHistory::velocity);
        return {std::move(h), std::move(q), std::move(k),
                balance(std::move(a), std::move(f), x.load)};
    }
};
struct Internal {
    PgValues position, direction, force, variation;
    Q width{}, derivative_width{};
};
Internal evaluate_internal(const DynamicPlate& p, PgChartInput position, PgChartInput direction,
                           PlateLimits limits, std::optional<PgTraceLimits> projection, Work& work,
                           const PlateSystem* retained, PlateSystem& assembled) {
    if (!projection) {
        auto a = take(plate_action(p.trial, position, direction, {}, limits, work.stop));
        return {std::move(a.position), std::move(a.direction), std::move(a.residual.internal),
                std::move(a.linearized.internal)};
    }
    const auto& chart = p.trial.chart;
    Internal out;
    out.direction = take(chart.tangent(direction, limits.chart, work.stop));
    if (!retained) {
        out.position = take(chart.position(position, limits.chart, work.stop));
        const auto full = take(PlateStiffness::original(p.trial, 256, limits, work.stop));
        assembled = take(
            full.assemble({chart.equations().data().id, out.position}, *projection, work.stop));
    }
    const auto& matrix = retained ? *retained : assembled;
    const auto n = out.direction.size();
    storage<PgTriple>(work, 2 * n, 3);
    if (!retained)
        out.force.resize(n);
    out.variation.resize(n);
    Q magnitude{};
    PlateInteger common = 1;
    // The chart copies free columns exactly. Pivot elimination can add
    // thousands of denominator bits unrelated to these input values.
    // Extend the free LCM to the original one, checking the same limit.
    const auto include = [&](std::size_t column) {
        for (const auto& x : out.direction.at(column)) {
            magnitude += abs(x);
            const auto den = denominator(x);
            common = (common / boost::multiprecision::gcd(common, den)) * den;
            if (boost::multiprecision::msb(common) >= work.cap.integer_bits)
                throw Code::ResourceExceeded;
        }
    };
    const auto& layout = chart.data();
    for (auto j : layout.free_columns)
        include(j);
    const PlateInteger free_common = common;
    for (const auto& pivot : layout.pivots)
        include(pivot.column);
    out.width = matrix.force_error;
    out.derivative_width = matrix.tangent_error * magnitude;
    work.check(out.width);
    work.check(out.derivative_width);
    storage<PlateInteger>(work, matrix.order, 1);
    std::vector<PlateInteger> scaled(matrix.order);
    const auto project = [&](std::size_t column, const PlateInteger& den) {
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& x = out.direction[column][k];
            scaled.at(3 * column + k) = numerator(x) * (den / denominator(x));
        }
    };
    for (auto j : layout.free_columns)
        project(j, free_common);
    // Pivot triples may come from constraints with nearly disjoint
    // denominator factors. Seed the first subtotal with the first LCM
    // extension. Put triples with more new than shared factors in the
    // other subtotal. Both denominators divide the checked common LCM.
    std::array<PlateInteger, 2> groups{free_common, free_common};
    PlateInteger second{};
    const auto count = layout.pivots.size();
    bool split = common != free_common && count > 1 && count <= work.cap.integer_bits &&
                 std::in_range<unsigned>(count);
    if (split) {
        for (unsigned i = 0; i < count; ++i) {
            work.charge(0);
            PlateInteger den = 1;
            for (const auto& q : out.direction[layout.pivots[i].column]) {
                const auto d = denominator(q);
                const PlateInteger factor = d / boost::multiprecision::gcd(den, d);
                den *= factor;
            }
            const PlateInteger shared = boost::multiprecision::gcd(groups[0], den);
            const PlateInteger extra = den / shared;
            if (groups[0] != free_common && extra > shared) {
                const PlateInteger factor = den / boost::multiprecision::gcd(groups[1], den);
                groups[1] *= factor;
                boost::multiprecision::bit_set(second, i);
            } else
                groups[0] *= extra;
        }
        split = second != 0;
    }
    const auto group = [&](std::size_t i) {
        return split && boost::multiprecision::bit_test(second, static_cast<unsigned>(i));
    };
    for (std::size_t j = 0; j < count; ++j)
        project(layout.pivots[j].column, split ? groups[group(j)] : common);
    if (split)
        for (auto& den : groups)
            den = common / den;
    const PlateInteger extend = common / free_common;
    const Q scale = matrix.scale / common;
    for (std::size_t i = 0; i < scaled.size(); ++i) {
        work.charge(scaled.size());
        if (!retained)
            out.force.at(i / 3)[i % 3] = matrix.force.at(i) * matrix.scale;
        PlateInteger sum = 0;
        if (magnitude != 0) {
            const auto add_column = [&](PlateInteger& subtotal, std::size_t column) {
                for (std::size_t j = 3 * column; j < 3 * column + 3; ++j) {
                    const auto hi = std::max(i, j), lo = std::min(i, j);
                    subtotal += matrix.tangent.at(hi * (hi + 1) / 2 + lo) * scaled[j];
                }
            };
            for (auto j : layout.free_columns)
                add_column(sum, j);
            // Bring the completed free subtotal to the original scale
            // once per row. Keep the complete pivot action and reactions.
            if (extend != 1)
                sum *= extend;
            if (split) {
                std::array<PlateInteger, 2> subtotals{};
                for (std::size_t j = 0; j < count; ++j)
                    add_column(subtotals[group(j)], layout.pivots[j].column);
                for (std::size_t j = 0; j < groups.size(); ++j)
                    sum += subtotals[j] * groups[j];
            } else
                for (const auto& pivot : layout.pivots)
                    add_column(sum, pivot.column);
        }
        out.variation.at(i / 3)[i % 3] = sum * scale;
        work.check(out.variation.at(i / 3)[i % 3]);
    }
    return out;
}
} // namespace
numeric::Result<PgValues> plate_mass(const PlateTrial& p, const Q& density, PgChartInput x,
                                     PgTraceLimits limits, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{limits, stop};
        return mass(p, density, x, w);
    });
}
numeric::Result<PlateStart> plate_start(const DynamicPlate& p, const Q& time, PlateEndpoint x,
                                        PgChartInput acceleration, PlateLimits limits,
                                        const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{limits.integration, stop};
        Step s(p, time, limits, w);
        s.compatible(acceleration);
        auto h = s.endpoint(x);
        storage<PgTriple>(w, s.free_count, 3);
        const PgValues zero(s.free_count);
        auto plate = take(plate_action(p.trial, x.position, {s.id, zero}, {}, limits, stop));
        storage<PgTriple>(w, s.n, 3);
        auto b = s.balance(PgValues(acceleration.values.begin(), acceleration.values.end()),
                           std::move(plate.residual.internal), x.load);
        for (const auto& residual : b.dual.free_force) {
            w.charge();
            if (residual != PgTriple{})
                throw Failure(Code::LinearUnconverged, "pg.dynamics.initial");
        }
        storage<PgTriple>(w, s.free_count + s.n, 3);
        auto prior = h;
        prior.origin = PlateOrigin::Taylor;
        prior.time -= p.step;
        w.check(prior.time);
        for (std::size_t i = 0; i < s.free_count; ++i)
            add(prior.position[i], x.velocity.values[i], -p.step, w);
        for (std::size_t i = 0; i < s.n; ++i)
            add(prior.velocity[i], b.acceleration[i], -p.step, w);
        return PlateStart{std::move(h), std::move(prior), std::move(plate.position), std::move(b)};
    });
}
struct Bdf2Point::Data {
    PlateSystem matrix;
    DynamicAction value;
    PlateHistory parent, earlier;
    PgValues velocity, load;
    Isotropic material;
    Rational density, step;
    PlateLimits limits;
    PgTraceLimits projection;

    static bool same(PgTraceLimits a, PgTraceLimits b) {
        return a.rows == b.rows && a.nonzeros == b.nonzeros && a.bytes == b.bytes &&
               a.actions == b.actions && a.integer_bits == b.integer_bits;
    }
    static bool same(const PlateHistory& a, const PlateHistory& b) {
        return a.id == b.id && a.time == b.time && a.origin == b.origin &&
               a.position == b.position && a.velocity == b.velocity;
    }
    void verify(const Step& s, PlateEndpoint x, PlateStencil history,
                PgTraceLimits projected) const {
        // Do not trust a reused address or a caller-provided state number.
        // dimensions also verifies the actual transform and frame identity.
        const auto& p = s.model;
        const auto& law = p.trial.material;
        const auto& base = value.endpoint;
        if (base.id != s.id || base.time != s.time || density != p.density || step != p.step ||
            material.young != law.young || material.poisson != law.poisson ||
            !same(projected, projection) || !same(s.limits.chart, limits.chart) ||
            !same(s.limits.integration, limits.integration) ||
            s.limits.determinant_splits != limits.determinant_splits || x.position.id != s.id ||
            x.velocity.id != s.id || x.load.id != s.id ||
            !std::ranges::equal(base.position, x.position.values) ||
            !std::ranges::equal(velocity, x.velocity.values) ||
            !std::ranges::equal(load, x.load.values) || !same(parent, history.parent) ||
            !same(earlier, history.earlier))
            throw Failure(Code::StaleGeneration, "pg.dynamics.point");
    }
};
numeric::Result<DynamicPair> plate_bdf2(const DynamicPlate& p, const Q& time, PlateEndpoint x,
                                        PlateEndpoint dx, PlateStencil history,
                                        std::optional<PlateStencil> dh, PlateLimits limits,
                                        const std::stop_token& stop,
                                        std::optional<PgTraceLimits> projection,
                                        Bdf2Point* point) noexcept {
    return attempt([&] {
        Work w{limits.integration, stop};
        Step s(p, time, limits, w);
        const auto* reuse = point ? point->state_.get() : nullptr;
        if (point && !projection)
            throw Code::InvalidInput;
        if (reuse)
            reuse->verify(s, x, history, *projection);
        else {
            s.check(history.parent, true);
            s.check(history.earlier, false);
        }
        if (dh) {
            s.check(dh->parent, true);
            s.check(dh->earlier, false);
            if (dh->earlier.origin != history.earlier.origin)
                throw Code::InvalidInput;
        }
        PlateSystem assembled;
        auto plate = evaluate_internal(p, x.position, dx.position, limits, projection, w,
                                       reuse ? &reuse->matrix : nullptr, assembled);
        if (point) {
            // Retain one value (3 free and 6 full vectors plus lambda),
            // two histories and the free velocity and full applied load.
            // On a hit the returned primal is a separate owned copy.
            storage<Bdf2Point::Data>(w, 1);
            storage<PgTriple>(
                w, 6 * s.free_count + 9 * s.n + s.chart.equations().data().original.size(), 3);
        }
        DynamicPair result{
            reuse ? reuse->value
                  : s.action(x, history, std::move(plate.position), std::move(plate.force)),
            s.action(dx, dh, std::move(plate.direction), std::move(plate.variation)), plate.width,
            plate.derivative_width};
        if (point && !reuse) {
            // Move the assembled matrix out of its projection workspace.
            point->state_ = std::make_shared<const Bdf2Point::Data>(
                Bdf2Point::Data{std::move(assembled), result.value, history.parent, history.earlier,
                                PgValues(x.velocity.values.begin(), x.velocity.values.end()),
                                PgValues(x.load.values.begin(), x.load.values.end()),
                                p.trial.material, p.density, p.step, limits, *projection});
        }
        return result;
    });
}
} // namespace uvlas::structure::shell
