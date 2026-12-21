#include "aero/packet.hpp"

#include "aero/p1_meter.hpp"
#include "aero/query.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>

namespace uvlas::aero::detail {
namespace {
using numeric::Code;
using p1::Raw;
using Wide = boost::multiprecision::number<
    boost::multiprecision::cpp_int_backend<32768, 32768, boost::multiprecision::signed_magnitude,
                                           boost::multiprecision::checked, void>,
    boost::multiprecision::et_off>;
struct Step {
    GeometryCost& usage;
    std::stop_token stop;
    void operator()(bool predicate = false) const {
        if (stop.stop_requested())
            throw Code::Cancelled;
        ++usage.steps;
        if (predicate)
            ++usage.predicate_steps;
    }
};
Raw delta(const Raw& a, const Raw& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
Raw cross(const Raw& a, const Raw& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Wide dot(const Raw& a, const Raw& b) {
    Wide sum = 0;
    for (std::size_t i = 0; i < 3; ++i)
        sum += Wide(a[i]) * Wide(b[i]);
    return sum;
}
struct Fraction {
    Wide n{}, d{1};
};
struct Metric {
    Raw cross_product;
    Wide area_square, length_square;
    std::array<Fraction, 7> distances;
    std::size_t best;
};
void classify(const p1::Resolved& q, Metric& m, GeometryData& out, Step step) {
    step(true);
    const auto& x = q.vertices;
    const auto e = delta(x[1], x[0]), f = delta(x[2], x[0]), r = delta(q.point, x[0]);
    m.cross_product = cross(e, f);
    m.area_square = dot(m.cross_product, m.cross_product);
    if (m.area_square == 0)
        throw Code::GeometryInvalid;
    step(true);
    const Wide h = dot(m.cross_product, r);
    out.plane_sign = h < 0 ? -1 : h > 0 ? 1 : 0;
    const auto u = dot(e, r), v = dot(f, r), g = dot(e, f);
    const Wide b = dot(f, f) * u - g * v, c = dot(e, e) * v - g * u, a = m.area_square - b - c;
    const bool inside = a >= 0 && b >= 0 && c >= 0;
    const int zeros =
        static_cast<int>(a == 0) + static_cast<int>(b == 0) + static_cast<int>(c == 0);
    out.projection = !inside      ? Projection::Outside
                     : zeros == 2 ? Projection::Vertex
                     : zeros == 1 ? Projection::Edge
                                  : Projection::Interior;
    auto& ds = m.distances;
    for (std::size_t i = 0; i < 3; ++i) {
        step(true);
        const auto w = delta(q.point, x[i]);
        ds[i] = {dot(w, w), 1};
    }
    m.length_square = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        step(true);
        const auto j = (i + 1) % 3;
        const auto t = delta(x[j], x[i]);
        const Wide l = dot(t, t), s = dot(t, delta(q.point, x[i]));
        m.length_square = std::max(m.length_square, l);
        if (s <= 0)
            ds[i + 3] = ds[i];
        else if (s >= l)
            ds[i + 3] = ds[j];
        else
            ds[i + 3] = {ds[i].n * l - s * s, l};
    }
    step(true);
    if (inside)
        ds[6] = {h * h, m.area_square};
    out.minimum_mask = 0;
    m.best = 0;
    for (std::size_t i = 0; i < (inside ? 7u : 6u); ++i) {
        step(true);
        const auto& best = ds[m.best];
        const Wide difference = ds[i].n * best.d - best.n * ds[i].d;
        if (difference < 0) {
            m.best = i;
            out.minimum_mask = 0;
        }
        if (difference <= 0)
            out.minimum_mask |= 1u << i;
    }
    step(true);
    const auto& best = ds[m.best];
    const Wide limit = 16 * m.length_square * best.d;
    out.separation = best.n > limit    ? Separation::Far
                     : best.n == limit ? Separation::Boundary
                                       : Separation::Near;
    out.work_exponent = static_cast<int>(boost::multiprecision::msb(m.length_square) / 2) - 2148;
    const auto facets = out.source.snapshot->topology().facets();
    const auto& target = *std::ranges::lower_bound(facets, out.source.target, {}, &Facet::id);
    if (m.best < 3)
        out.nearest = target.vertices[m.best];
    else if (m.best < 6)
        out.nearest = target.geometry[m.best - 3].id;
    else
        out.nearest = target.id;
    const bool contact = best.n == 0;
    if (contact != q.belongs || (contact && q.radius == 0))
        throw Code::GeometryInvalid;
    out.support = q.support;
    out.incidence = contact ? Incidence::Verified : Incidence::Detached;
}
int order(const Wide& a) {
    return static_cast<int>(boost::multiprecision::msb(a));
}
// Compare nonnegative dyadics without materializing a large exponent gap.
int compare(const Wide& a, int e, const Wide& b, int f) {
    if (a == 0 || b == 0)
        return a == b ? 0 : a == 0 ? -1 : 1;
    const int d = order(a) + e - order(b) - f;
    if (d != 0)
        return d;
    return (a << std::max(e - f, 0)).compare(b << std::max(f - e, 0));
}
struct Bounds {
    Wide low, high;
    int exponent;
    bool negative;
};
Bounds dyadic(const Wide& value, int exponent) {
    return {abs(value), abs(value), exponent, value < 0};
}
struct RootScratch {
    Wide numerator, denominator, quotient, root, candidate, square;
    Bounds sqrt(const Wide& n, const Wide& d, int exponent, bool negative, Step step) {
        if (n == 0)
            return dyadic(0, 0);
        int q = order(n) - order(d);
        if (compare(n, 0, d, q) < 0)
            --q;
        const int t = (q - (q % 2 != 0 ? 1 : 0)) / 2;
        const int shift = 512 - 2 * t;
        numerator = n << std::max(shift, 0);
        denominator = d << std::max(-shift, 0);
        quotient = numerator / denominator;
        root = 0;
        for (int i = 256; i >= 0; --i) {
            step();
            candidate = root + (Wide(1) << i);
            square = candidate * candidate;
            if (square <= quotient)
                root = candidate;
        }
        const bool precise = root * root * denominator == numerator;
        return {root, precise ? root : root + 1, exponent + t - 256, negative};
    }
};
// Remove the leading representable word from a nonnegative grid integer.
// For the radius, keep any discarded positive remainder by rounding upward.
double take(Wide& value, int exponent, bool upward) {
    if (value == 0)
        return 0;
    const int shift = std::max({0, order(value) - 52, -1074 - exponent});
    Wide word = value >> shift;
    value -= word << shift;
    if (upward && value != 0)
        ++word;
    const double result = std::ldexp(word.convert_to<double>(), exponent + shift);
    if (!std::isfinite(result) || (word != 0 && result == 0))
        throw Code::PrecisionUnresolved;
    return result;
}
struct Converter {
    GeometryAccuracy accuracy;
    const Wide& length_square;
    Step step;
    P1Enclosure operator()(Bounds bounds, int dimension) const {
        step();
        const int top = bounds.high == 0 ? 0 : order(bounds.high) + bounds.exponent;
        const int bottom =
            bounds.low == 0
                ? 0
                : static_cast<int>(boost::multiprecision::lsb(bounds.low)) + bounds.exponent;
        const int power = (top > 1023 || bottom < -1074) ? top - 1022 : 0;
        const int exponent = bounds.exponent - power;
        const Wide spread = bounds.high - bounds.low;
        double hi = take(bounds.low, exponent, false);
        double lo =
            accuracy.precision == P1Precision::TwoWord ? take(bounds.low, exponent, false) : 0;
        bounds.low += spread;
        const double radius = take(bounds.low, exponent, true);
        step();
        // Square the requested full width. Both decoded words use 2^-2148,
        // and each power of the squared length contributes another 2^-4296.
        if (radius != 0) {
            const Wide r = decode(radius), tau = decode(accuracy.width);
            Wide rhs = tau * tau;
            for (int i = 0; i < dimension; ++i)
                rhs *= length_square;
            if (compare(r * r, 2 * (power + 1), rhs, -4296 * dimension) > 0)
                throw Code::PrecisionUnresolved;
        }
        if (bounds.negative) {
            hi = -hi;
            lo = -lo;
        }
        return {{hi, lo}, radius, power};
    }
};
void convert(GeometryData& out, const p1::Resolved& q, const Metric& m, RootScratch& root,
             Step step) {
    const Converter enclose{out.accuracy, m.length_square, step};
    for (std::size_t i = 0; i < 3; ++i) {
        out.position[i] = enclose(dyadic(Wide(q.point[i]), -2148), 1);
        const Wide c = m.cross_product[i];
        out.area[i] = enclose(dyadic(c, -4297), 2);
        out.normal[i] = enclose(root.sqrt(c * c, m.area_square, 0, c < 0, step), 0);
    }
    out.length = enclose(root.sqrt(m.length_square, 1, -2148, false, step), 1);
    const auto& dist = m.distances[m.best];
    out.distance = enclose(root.sqrt(dist.n, dist.d, -2148, false, step), 1);
    out.radius = enclose(dyadic(Wide(q.radius), -2148), 1);
}
struct Release {
    std::atomic_flag& busy;
    ~Release() {
        busy.clear(std::memory_order_release);
    }
};
constexpr std::uint64_t resolve_steps = 18, predicate_steps = 17, conversion_steps = 12 * (257 + 2);
constexpr std::uint64_t scratch_forecast = 7 * 32768 / 8;
} // namespace
struct GeometryWorkspace::Scratch {
    p1::Resolved resolved;
    Metric metric;
    RootScratch root;
};
GeometryWorkspace::GeometryWorkspace() noexcept = default;
GeometryWorkspace::GeometryWorkspace(std::pmr::memory_resource& resource) noexcept
    : scratch_(&resource) {}
GeometryWorkspace::~GeometryWorkspace() = default;
numeric::Result<GeometryCost> GeometryWorkspace::plan(const Contact::Owner& owner) noexcept {
    if (!owner)
        return std::unexpected(numeric::Failure(Code::InvalidInput, "geometry plan"));
    const auto in = owner->topology().input();
    // One named identity stage per input record, followed by the local reads,
    // finite-triangle predicates and worst-case 257-bit conversions.
    std::uint64_t steps = resolve_steps + predicate_steps + conversion_steps;
    for (auto count : {in.points.size(), in.edges.size(), in.faces.size(), in.trailing.size()}) {
        if (count > std::numeric_limits<std::uint64_t>::max() - steps)
            return std::unexpected(numeric::Failure(Code::ResourceExceeded, "geometry plan"));
        steps += count;
    }
    return GeometryCost{sizeof(Scratch), sizeof(GeometryPacket), scratch_forecast, steps,
                        predicate_steps};
}
numeric::Result<GeometryPacket::Owner>
GeometryWorkspace::prepare(const P1Query& query, const GeometryKey& expected,
                           GeometryContext current, GeometryAccuracy accuracy,
                           GeometryLimits limits, std::stop_token stop) noexcept {
    if (busy_.test_and_set(std::memory_order_acquire))
        return std::unexpected(numeric::Failure(Code::InvalidInput, "geometry workspace busy"));
    Release release{busy_};
    try {
        if (accuracy.precision != P1Precision::Binary64 &&
            accuracy.precision != P1Precision::TwoWord)
            throw Code::PrecisionUnsupported;
        if (!std::isfinite(accuracy.width) || accuracy.width < 0)
            throw Code::InvalidInput;
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (limits.mode != Admission::Estimate)
            throw Code::Unsupported;
        auto requested = plan(query.snapshot);
        if (!requested)
            return std::unexpected(requested.error());
        const auto& cap = limits.capacity;
        if (requested->workspace_bytes > cap.workspace_bytes ||
            requested->result_bytes > cap.result_bytes ||
            requested->boost_forecast > cap.boost_forecast || requested->steps > cap.steps ||
            requested->predicate_steps > cap.predicate_steps)
            throw Code::ResourceExceeded;
        auto key = identify(query.snapshot, query.radius, current, stop);
        if (!key)
            return std::unexpected(key.error());
        if (*key != expected)
            throw Code::StaleGeneration;
        if (scratch_.empty())
            scratch_.resize(1);
        auto result = std::make_shared<GeometryPacket>(GeometryPacket::Factory{});
        auto& data = result->data_;
        data.source = query;
        data.key = *key;
        data.accuracy = accuracy;
        data.usage = *requested;
        data.usage.steps -= predicate_steps + conversion_steps;
        data.usage.predicate_steps = 0;
        auto& scratch = scratch_.front();
        scratch.resolved = p1::resolve(query, stop);
        Step step{data.usage, stop};
        classify(scratch.resolved, scratch.metric, data, step);
        convert(data, scratch.resolved, scratch.metric, scratch.root, step);
        return result;
    } catch (Code reason) {
        numeric::Failure error(reason, "local geometry");
        error.generation = numeric::Generation{current.current.value};
        error.id = numeric::PhysicalId{query.target.value};
        return std::unexpected(error);
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "local geometry"));
    } catch (...) {
        return std::unexpected(
            numeric::Failure(Code::PrecisionUnresolved, "local geometry arithmetic"));
    }
}
numeric::Result<P1Result> GeometryPacket::evaluate(const GeometryKey& expected, P1Accuracy accuracy,
                                                   std::stop_token stop) const noexcept {
    P1Workspace workspace;
    return workspace.evaluate(*this, expected, accuracy, stop);
}
struct P1Workspace::Scratch {
    p1::Resolved resolved;
};
P1Workspace::P1Workspace() noexcept = default;
P1Workspace::P1Workspace(std::pmr::memory_resource& resource) noexcept : scratch_(&resource) {}
P1Workspace::~P1Workspace() = default;
numeric::Result<P1Result> P1Workspace::evaluate(const GeometryPacket& packet,
                                                const GeometryKey& expected, P1Accuracy accuracy,
                                                std::stop_token stop) noexcept {
    if (busy_.test_and_set(std::memory_order_acquire))
        return std::unexpected(numeric::Failure(Code::InvalidInput, "P1 workspace busy"));
    Release release{busy_};
    const auto& data = packet.data();
    try {
        if (expected != data.key)
            throw Code::StaleGeneration;
        if (accuracy.precision != P1Precision::Binary64 &&
            accuracy.precision != P1Precision::TwoWord)
            throw Code::PrecisionUnsupported;
        for (double x : {accuracy.basis_width, accuracy.derivative_width})
            if (!std::isfinite(x) || x < 0)
                throw Code::InvalidInput;
        if (stop.stop_requested())
            throw Code::Cancelled;
        auto cost = plan_p1(0, 1);
        if (!cost)
            return std::unexpected(cost.error());
        p1::admit(*cost, accuracy.budget);
        if (scratch_.empty())
            scratch_.resize(1);
        auto result =
            p1::evaluate_terms(data.source, accuracy, {}, false, stop, &scratch_[0].resolved);
        if (result &&
            ((result->branch == P1Branch::Gauss12) != (data.separation == Separation::Far) ||
             result->incidence != data.incidence || result->support != data.support))
            throw Code::GeometryInvalid;
        return result;
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "P1 workspace"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "P1 workspace"));
    } catch (...) {
        return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "P1 workspace"));
    }
}
} // namespace uvlas::aero::detail
