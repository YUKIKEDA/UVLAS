#include "structure/pg_initial_points.hpp"

#include "structure/pg_chart_detail.hpp"

#include <tuple>
namespace uvlas::structure {
namespace {
using namespace chart_detail;
void require(bool yes) {
    if (!yes)
        throw Code::InvalidInput;
}
unsigned cell(const Q& x, PgPointSide side, unsigned n, Work& w) {
    require(x >= 0 && x <= 1);
    const Q z = x * 2 * n;
    w.check(z);
    const auto i = (numerator(z) / denominator(z)).convert_to<unsigned>();
    if (denominator(z) != 1) {
        require(side == PgPointSide::Interior);
        return i;
    }
    if (side == PgPointSide::Lower) {
        require(i > 0);
        return i - 1;
    }
    require(side == PgPointSide::Upper && x < 1);
    return i;
}
PgSample locate(const PgGlobalPatch& patch, const PgInitialPoint& point, Work& w) {
    const auto& [s, t, z] = point.coordinates;
    require(z >= -1 && z <= 1);
    const auto n = patch.transform.basis().graph.n;
    const auto i = cell(s, point.side_s, n, w), j = cell(t, point.side_t, n, w);
    for (const auto& tri : patch.partition.data().volumes) {
        w.charge();
        if (tri.cell_s != i || tri.cell_t != j || z < tri.lower || z > tri.upper)
            continue;
        const auto& [a, b, c] = tri.vertices;
        const Q det = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
        if (det <= 0 || tri.lower >= tri.upper)
            throw Code::GeometryInvalid;
        w.check(det);
        const Q u = ((s - a.s) * (c.t - a.t) - (t - a.t) * (c.s - a.s)) / det;
        const Q v = ((b.s - a.s) * (t - a.t) - (b.t - a.t) * (s - a.s)) / det;
        w.check(u);
        w.check(v);
        if (u >= 0 && v >= 0 && u + v <= 1) {
            const Q depth = (z - tri.lower) / (tri.upper - tri.lower);
            w.check(depth);
            return {tri, {u, v, depth}};
        }
    }
    throw Code::InvalidInput;
}
// a+b sqrt(g) <= 0. Square only after establishing the signs.
bool nonpositive(const Q& a, const Q& b, const Q& g, Work& w) {
    w.check(a);
    w.check(b);
    if (b == 0)
        return a <= 0;
    if (a == 0)
        return b < 0;
    if ((a < 0) == (b < 0))
        return a < 0;
    const Q x = a * a, y = b * b * g;
    w.check(x);
    w.check(y);
    return a < 0 ? x >= y : x <= y;
}
PgVector evaluate(const PgSamples& samples, std::span<const PgTriple> values, Work& w) {
    require(samples.shapes.size() == values.size());
    PgVector result{};
    for (std::size_t j = 0; j < values.size(); ++j) {
        const auto& shape = samples.shapes[j].value;
        for (unsigned k = 0; k < 3; ++k) {
            auto& r = result[k];
            r.a += shape.a * values[j][k];
            r.b += shape.b * values[j][k];
            w.check(r.a);
            w.check(r.b);
        }
    }
    return result;
}
void compare(const PgInitialPoint& p, const PgVector& delta, const PgVector& base, const Q& g,
             Code code, Work& w) {
    for (unsigned k = 0; k < 3; ++k) {
        const Q a = delta[k].a - base[k].a - p.value[k], b = delta[k].b - base[k].b;
        const auto& bound = p.tolerance[k];
        require(bound >= 0);
        if (!nonpositive(a - bound, b, g, w) || !nonpositive(-a - bound, -b, g, w)) {
            Failure error(code, "initial.point");
            error.component = k;
            error.id = numeric::PhysicalId{p.physical};
            throw error;
        }
    }
}
auto key(const PgInitialPoint& p) {
    return std::tie(p.physical, p.quantity, p.side_s, p.side_t, p.coordinates);
}
} // namespace
numeric::Result<PgFixedInitial>
checked_initial(const PgSparseChart& chart, PgChartInput r, PgChartInput u,
                std::span<const PgGlobalPatch> patches, std::span<const PgPatchIncrement> fields,
                std::span<const PgInitialPoint> points, PgTraceLimits cap,
                const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{cap, stop};
        work.charge();
        require(patches.size() == fields.size());
        if (points.size() > cap.rows)
            throw Code::ResourceExceeded;
        const auto& blocks = chart.equations().data().blocks;
        require(patches.size() == blocks.size());
        for (std::size_t i = 0; i < patches.size(); ++i) {
            const auto& p = patches[i];
            if (p.physical != blocks[i].physical ||
                identity({p.transform, p.partition, p.frame, {}, {}}, work) != blocks[i].basis)
                throw Code::StaleGeneration;
        }
        auto state = initial_on_chart(chart, r, u, fields, cap, stop);
        if (!state)
            throw state.error();
        if (points.empty())
            return std::move(*state);
        const auto q = chart.position(r, cap, stop);
        if (!q)
            throw q.error();
        const auto v = chart.tangent(u, cap, stop);
        if (!v)
            throw v.error();
        storage<const PgInitialPoint*>(work, points.size());
        std::vector<const PgInitialPoint*> ordered;
        ordered.reserve(points.size());
        for (const auto& p : points) {
            for (const auto* triple : {&p.coordinates, &p.value, &p.tolerance})
                for (const auto& x : *triple)
                    work.check(x);
            ordered.push_back(&p);
        }
        std::ranges::sort(ordered, [&](const auto* a, const auto* b) {
            work.charge();
            return key(*a) < key(*b);
        });
        for (std::size_t i = 1; i < ordered.size(); ++i) {
            work.charge();
            require(key(*ordered[i - 1]) != key(*ordered[i]));
        }
        for (const auto& point : points) {
            const auto it = std::ranges::find_if(blocks, [&](const auto& x) {
                work.charge();
                return x.physical == point.physical;
            });
            require(it != blocks.end());
            const auto index = static_cast<std::size_t>(it - blocks.begin());
            const auto& patch = patches[index];
            const std::array sample{locate(patch, point, work)};
            const auto values = pg_samples(patch.transform, patch.frame, sample,
                                           {cap.actions - work.actions, cap.integer_bits},
                                           cap.bytes - work.bytes, stop);
            if (!values)
                throw values.error();
            work.charge(values->visits);
            const bool speed = point.quantity == PgInitialQuantity::Velocity;
            require(speed || point.quantity == PgInitialQuantity::Displacement);
            const auto& field = fields[index].field;
            const auto& g = values->geometry.front().g;
            const auto supplied =
                evaluate(*values, speed ? field.velocity : field.displacement, work);
            compare(point, supplied, {}, g, Code::InvalidInput, work);
            auto at_point = [&](const PgValues& x) {
                return evaluate(*values, std::span(x).subspan(it->offset, it->columns), work);
            };
            const auto retained = at_point(speed ? state->velocity : state->position);
            const auto equilibrium = at_point(speed ? *v : *q);
            compare(point, retained, equilibrium, g, Code::PrecisionUnresolved, work);
        }
        return std::move(*state);
    });
}
} // namespace uvlas::structure
