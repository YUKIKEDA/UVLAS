#include "coupled/pg_transfer.hpp"

#include <set>
#include <utility>
namespace uvlas::coupled::transfer {
namespace {
using numeric::Code;
using numeric::Failure;
using S = Scalar;
S checked(S x) {
    if (!isfinite(x))
        throw Failure(Code::Nonfinite, "transfer.finite");
    return x;
}
Vec cross(const Vec& a, const Vec& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
S dot(const Vec& a, const Vec& b) {
    return checked(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
}
void add(Vec& y, const S& w, const Vec& x) {
    for (unsigned k = 0; k < 3; ++k)
        y[k] = checked(y[k] + w * x[k]);
}
void normal(Value& x, Value& d) {
    const Vec area = cross(x.chord, x.span);
    const S length = sqrt(dot(area, area));
    if (length <= 0)
        throw Failure(Code::GeometryInvalid, "transfer.area");
    add(x.normal, 1 / length, area);
    auto da = cross(d.chord, x.span);
    add(da, 1, cross(x.chord, d.span));
    add(da, -dot(x.normal, da), x.normal);
    add(d.normal, 1 / length, da);
}
} // namespace
numeric::Result<Result> apply(Patch patch, State state, std::span<const Load> loads,
                              structure::shell::Limits limits, const std::stop_token& stop) noexcept
    try {
    auto tick = [&]() {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "transfer.cancel");
        if (!limits.visits)
            throw Failure(Code::ResourceExceeded, "transfer.visits");
        --limits.visits;
    };
    tick();
    if (state.key != patch.key)
        throw Failure(Code::StaleGeneration, "transfer.key");
    const auto& rows = patch.rows;
    const auto n = rows.columns, count = patch.sites.size();
    if (!n || n > 933 || !count || rows.geometry.size() != count ||
        rows.shapes.size() / n != count || rows.shapes.size() % n || state.q.size() != n ||
        state.v.size() != n || state.dq.size() != n || state.dv.size() != n)
        throw Failure(Code::InvalidInput, "transfer.size");
    const auto fixed = 2 * n * sizeof(Vec);
    if (fixed > limits.bytes || count > (limits.bytes - fixed) / (sizeof(Output) + 128))
        throw Failure(Code::ResourceExceeded, "transfer.capacity");
    Result result{patch.key, {}, {}, {}};
    result.sites.reserve(count);
    result.generalized.resize(n);
    result.delta.resize(n);
    std::set<std::pair<Kind, std::uint64_t>> seen;
    std::size_t vertex = 0;
    for (std::size_t p = 0; p < count; ++p) {
        tick();
        const auto& site = patch.sites[p];
        if ((site.kind != Kind::Vertex && site.kind != Kind::Collocation) ||
            !seen.emplace(site.kind, site.id).second)
            throw Failure(Code::InvalidInput, "transfer.site");
        const Load* load = nullptr;
        if (site.kind == Kind::Vertex) {
            if (vertex >= loads.size() || loads[vertex].vertex != site.id)
                throw Failure(Code::InvalidInput, "transfer.load_id");
            load = &loads[vertex++];
        }
        const auto& geo = rows.geometry[p];
        if (geo.g <= 0)
            throw Failure(Code::GeometryInvalid, "transfer.reference");
        const S root = checked(sqrt(geo.g.convert_to<S>()));
        auto real = [&](const structure::PgRadical& r) {
            return checked(r.a.convert_to<S>() + root * r.b.convert_to<S>());
        };
        auto tangent = [&](const std::array<S, 2>& d) {
            Vec x{};
            for (unsigned i = 0; i < 3; ++i)
                x[i] = checked(d[0] * real(geo.jacobian[i][0]) + d[1] * real(geo.jacobian[i][1]));
            return x;
        };
        const auto chord = tangent(site.chord), span = tangent(site.span);
        Output y{site, {}, {}};
        for (std::size_t i = 0; i < n; ++i) {
            tick();
            const auto& shape = rows.shapes[p * n + i];
            const S w = real(shape.value);
            const Vec gradient{real(shape.gradient[0]), real(shape.gradient[1]),
                               real(shape.gradient[2])};
            const S dc = dot(gradient, chord), ds = dot(gradient, span);
            auto project = [&](Value& x, const Vec& q, const Vec& v) {
                add(x.position, w, q);
                add(x.velocity, w, v);
                add(x.chord, dc, q);
                add(x.span, ds, q);
            };
            project(y.current, state.q[i], state.v[i]);
            project(y.delta, state.dq[i], state.dv[i]);
            if (load) {
                add(result.generalized[i], w, load->force);
                add(result.delta[i], w, load->delta);
            }
        }
        normal(y.current, y.delta);
        result.sites.push_back(std::move(y));
    }
    if (vertex != loads.size())
        throw Failure(Code::InvalidInput, "transfer.extra_load");
    return result;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "transfer.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "transfer.arithmetic"));
}
} // namespace uvlas::coupled::transfer
