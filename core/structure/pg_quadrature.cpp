#include "structure/pg_quadrature.hpp"

#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::structure {
namespace {
using Q = Rational;
using R = PgRadical;
using Vec = PgVector;
using Size = std::uint64_t;
using numeric::Code;
using numeric::Failure;
template <class F>
auto attempt(const F& run) noexcept -> numeric::Result<decltype(run())> {
    try {
        return run();
    } catch (const Failure& f) {
        return std::unexpected(f);
    } catch (Code c) {
        return std::unexpected(Failure(c, "pg.quadrature"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.quadrature.bytes"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.quadrature.size"));
    } catch (...) {
        return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.quadrature.arithmetic"));
    }
}
Size product(Size x, Size y) {
    constexpr auto maximum = static_cast<Size>(std::numeric_limits<std::int64_t>::max());
    if (y != 0 && x > maximum / y)
        throw Code::ResourceExceeded;
    return x * y;
}
Size sum(Size x, Size y) {
    constexpr auto maximum = static_cast<Size>(std::numeric_limits<std::int64_t>::max());
    if (x > maximum || y > maximum - x)
        throw Code::ResourceExceeded;
    return x + y;
}
struct Work {
    const std::stop_token& stop;
    Size left, bits;
    void charge(Size n = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (n > left)
            throw Code::ResourceExceeded;
        left -= n;
    }
    void check(const Q& x) {
        charge();
        if (boost::multiprecision::msb(denominator(x)) >= bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= bits))
            throw Code::ResourceExceeded;
    }
    void check(const R& x) {
        check(x.a);
        check(x.b);
    }
};
void check_rule(PgRule rule, bool interior, bool first, Work& work) {
    Q mass = 0, moment = 0;
    const Q* previous = nullptr;
    for (const auto& [x, w] : rule) {
        work.check(x);
        work.check(w);
        if (x < 0 || x > 1 || (interior && (x == 0 || x == 1)) || (previous && *previous >= x) ||
            w <= 0)
            throw Code::InvalidInput;
        previous = &x;
        mass += w;
        work.check(mass);
        if (first) {
            moment += x * w;
            work.check(moment);
        }
    }
    if (mass != 1 || (first && moment != Q(1, 2)))
        throw Code::InvalidInput;
}
struct Counts {
    Size volume, horizontal, lateral, bytes;
};
Counts plan(const PgPartitionData& d, PgRule a, PgRule b, PgRule z, PgRule edge, PgRule depth,
            PgQuadratureLimits limit) {
    if (d.volumes.empty() || d.horizontal.empty() || d.lateral.empty() || a.empty() || b.empty() ||
        z.empty() || edge.empty() || depth.empty())
        throw Code::InvalidInput;
    const auto triangle = product(a.size(), b.size());
    const auto v = product(product(d.volumes.size(), triangle), z.size());
    const auto h = product(d.horizontal.size(), triangle);
    const auto l = product(d.lateral.size(), product(edge.size(), depth.size()));
    const auto points = sum(v, sum(h, l));
    // Additional native payload. Multiprecision heap storage, Gram and
    // evaluation scratch are distinct from the owned sample array sizes.
    const auto bytes = sum(sizeof(PgQuadrature), sum(product(v, sizeof(PgVolumeSample)),
                                                     product(sum(h, l), sizeof(PgFaceSample))));
    if (points > limit.points || bytes > limit.bytes || points > limit.actions)
        throw Code::ResourceExceeded;
    return {v, h, l, bytes};
}
void fill(PgQuadratureData& out, const PgPartitionData& d, PgRule a, PgRule b, PgRule z,
          PgRule edge, PgRule depth, Work& work) {
    for (std::size_t i = 0; i < d.volumes.size(); ++i) {
        work.charge();
        const auto& volume = d.volumes[i];
        const auto& tri = d.triangles.at(i / d.mesh.layers.size());
        const Q scale = tri.twice_area * (volume.upper - volume.lower);
        work.check(scale);
        if (scale <= 0 || tri.piece != volume.piece)
            throw Code::GeometryInvalid;
        Q mass = 0;
        for (const auto& u : a)
            for (const auto& v : b) {
                const Q y = (1 - u.x) * v.x, area = (1 - u.x) * u.weight * v.weight;
                work.check(y);
                work.check(area);
                for (const auto& k : z) {
                    const Q w = area * k.weight, mapped = scale * w;
                    work.check(w);
                    work.check(mapped);
                    out.volumes.push_back({i, {u.x, y, k.x}, w, mapped});
                    mass += w;
                }
            }
        if (mass != Q(1, 2))
            throw Code::PrecisionUnresolved;
    }
    for (std::size_t i = 0; i < d.horizontal.size(); ++i) {
        const auto& face = d.horizontal[i];
        Q mass = 0;
        for (const auto& u : a)
            for (const auto& v : b) {
                const Q y = (1 - u.x) * v.x, w = (1 - u.x) * u.weight * v.weight;
                work.check(y);
                work.check(w);
                out.horizontal.push_back({i, face.volume, {u.x, y, face.upper ? 1 : 0}, w});
                mass += w;
            }
        if (mass != Q(1, 2))
            throw Code::PrecisionUnresolved;
    }
    for (std::size_t i = 0; i < d.lateral.size(); ++i) {
        const auto& face = d.lateral[i];
        Q mass = 0;
        for (const auto& t : edge) {
            const Q u = (1 - t.x) * face.start_uv.s + t.x * face.end_uv.s;
            const Q v = (1 - t.x) * face.start_uv.t + t.x * face.end_uv.t;
            work.check(u);
            work.check(v);
            for (const auto& k : depth) {
                const Q w = t.weight * k.weight;
                work.check(w);
                out.lateral.push_back({i, face.volume, {u, v, k.x}, w});
                mass += w;
            }
        }
        if (mass != 1)
            throw Code::PrecisionUnresolved;
    }
}
R scale(const R& x, const Q& a) {
    return {x.a * a, x.b * a};
}
R add(const R& x, const R& y) {
    return {x.a + y.a, x.b + y.b};
}
R multiply(const R& x, const R& y, const Q& g) {
    return {x.a * y.a + x.b * y.b * g, x.a * y.b + x.b * y.a};
}
Vec vector_area(const PgReferencePoint& point, const PgPartitionData& d, const PgFaceSample& sample,
                PgFaceKind kind) {
    const auto& j = point.jacobian;
    Vec a{}, b{};
    if (kind == PgFaceKind::Horizontal) {
        const auto& face = d.horizontal.at(sample.face);
        const auto& triangle = d.triangles.at(sample.volume / d.mesh.layers.size());
        const Q factor = face.upper ? triangle.twice_area : -triangle.twice_area;
        for (unsigned i = 0; i < 3; ++i) {
            a[i] = scale(j[i][0], factor);
            b[i] = j[i][1];
        }
    } else {
        const auto& face = d.lateral.at(sample.face);
        const auto& layer = d.mesh.layers.at(face.layer_index);
        for (unsigned i = 0; i < 3; ++i) {
            a[i] = add(scale(j[i][0], face.delta.s), scale(j[i][1], face.delta.t));
            b[i] = scale(j[i][2], layer.upper - layer.lower);
        }
    }
    Vec area;
    for (unsigned i = 0; i < 3; ++i) {
        const auto k = (i + 1) % 3, l = (i + 2) % 3;
        area[i] = add(multiply(a[k], b[l], point.g), scale(multiply(a[l], b[k], point.g), -1));
    }
    return area;
}
template <class Sample>
PgReferencePoint reference(const PgQuadratureData& data, const PgPartitionData& d, const PgRank& r,
                           PgBasisIndex column, const PgFrame& frame, const Sample& sample,
                           Work& work) {
    work.charge();
    const auto& b = r.data();
    if (d.volumes.empty() || b.basis.empty())
        throw Code::InvalidInput;
    if (d.identity != data.identity || b.graph.n != d.graph.n || b.graph.x0 != d.graph.x0 ||
        b.graph.width != d.graph.width || b.graph.sweep != d.graph.sweep ||
        b.graph.height != d.graph.height || b.domain.size() != d.domain.size() ||
        b.area.size() != d.cells.size())
        throw Code::StaleGeneration;
    for (std::size_t i = 0; i < b.area.size(); ++i) {
        work.charge();
        if (b.area[i] != d.cells[i].area)
            throw Code::StaleGeneration;
    }
    for (std::size_t i = 0; i < b.domain.size(); ++i) {
        work.charge();
        if (b.domain[i] != d.domain[i])
            throw Code::StaleGeneration;
    }
    auto point = pg_reference(r, column, frame, d.volumes.at(sample.volume), sample.location,
                              {work.left, work.bits}, work.stop);
    if (!point)
        throw point.error();
    work.charge(point->visits);
    return std::move(*point);
}
} // namespace
numeric::Result<PgQuadrature> PgQuadrature::make(const PgPartition& partition, PgRule a, PgRule b,
                                                 PgRule z, PgQuadratureLimits limits,
                                                 const std::stop_token& stop) noexcept {
    return make(partition, a, b, z, a, z, limits, stop);
}
numeric::Result<PgQuadrature> PgQuadrature::make(const PgPartition& partition, PgRule a, PgRule b,
                                                 PgRule z, PgRule edge, PgRule depth,
                                                 PgQuadratureLimits limits,
                                                 const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{stop, limits.actions, limits.integer_bits};
        work.charge(0);
        const auto& d = partition.data();
        const auto counts = plan(d, a, b, z, edge, depth, limits);
        check_rule(a, true, true, work);
        check_rule(b, true, false, work);
        check_rule(z, true, false, work);
        check_rule(edge, false, false, work);
        check_rule(depth, false, false, work);
        PgQuadrature result;
        auto& out = result.data_;
        out.identity = d.identity;
        out.bytes = counts.bytes;
        out.volumes.reserve(counts.volume);
        out.horizontal.reserve(counts.horizontal);
        out.lateral.reserve(counts.lateral);
        fill(out, d, a, b, z, edge, depth, work);
        work.charge(0);
        out.actions = limits.actions - work.left;
        return result;
    });
}
numeric::Result<PgWeightedVolume> PgQuadrature::volume(const PgPartition& partition,
                                                       const PgRank& rank, PgBasisIndex column,
                                                       const PgFrame& frame, std::size_t sample,
                                                       PgReferenceLimits limits,
                                                       const std::stop_token& stop) const noexcept {
    return attempt([&] {
        if (sample >= data_.volumes.size())
            throw Code::InvalidInput;
        Work work{stop, limits.visits, limits.integer_bits};
        const auto& value = data_.volumes[sample];
        auto point = reference(data_, partition.data(), rank, column, frame, value, work);
        const auto measure = scale(point.determinant, value.mapped_weight);
        work.check(measure);
        point.visits = limits.visits - work.left;
        return PgWeightedVolume{std::move(point), measure};
    });
}
numeric::Result<PgWeightedFace> PgQuadrature::face(const PgPartition& partition, const PgRank& rank,
                                                   PgBasisIndex column, const PgFrame& frame,
                                                   PgFaceKind kind, std::size_t sample,
                                                   PgReferenceLimits limits,
                                                   const std::stop_token& stop) const noexcept {
    return attempt([&] {
        if (kind != PgFaceKind::Horizontal && kind != PgFaceKind::Lateral)
            throw Code::InvalidInput;
        const auto& samples = kind == PgFaceKind::Horizontal ? data_.horizontal : data_.lateral;
        if (sample >= samples.size())
            throw Code::InvalidInput;
        Work work{stop, limits.visits, limits.integer_bits};
        const auto& value = samples[sample];
        auto point = reference(data_, partition.data(), rank, column, frame, value, work);
        const auto area = vector_area(point, partition.data(), value, kind);
        R squared{};
        for (const auto& x : area) {
            work.check(x);
            squared = add(squared, multiply(x, x, point.g));
        }
        work.check(squared);
        // Exact sign in the common positive square-root branch.
        if ((squared.a <= 0 && squared.b <= 0) ||
            (squared.a < 0 && squared.a * squared.a >= point.g * squared.b * squared.b) ||
            (squared.b < 0 && squared.a * squared.a <= point.g * squared.b * squared.b))
            throw Code::GeometryInvalid;
        point.visits = limits.visits - work.left;
        return PgWeightedFace{std::move(point), area, squared, value.weight};
    });
}
} // namespace uvlas::structure
