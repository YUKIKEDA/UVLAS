#include "coupled/free_age.hpp"

#include "aero/p1_meter.hpp"
#include "aero/scatter_replay.hpp"
#include "aero/steady_strips.hpp"
#include "coupled/pg_grid.hpp"

#include <utility>

namespace uvlas::coupled::j1 {
namespace {
namespace ad = aero::detail;
namespace p1 = ad::p1;
using numeric::Code;
using numeric::Failure;
using structure::Rational;
template <typename T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
Rational exact(numeric::WordPair x) {
    return Rational(x.hi) + Rational(x.lo);
}
numeric::Result<AgeBalance> transport(const ad::WingSolution& wing, const Conditions& a,
                                      const TangentLimits& limits, const std::stop_token& stop,
                                      bool derivative, std::span<const ad::PointVariation> motion,
                                      std::span<const ad::WingRowVariation> circulation,
                                      const aero::Position& delta_wind,
                                      std::optional<ad::StaticReplay> replay = {}) noexcept try {
    grid::Work work{limits.value.actions, stop};
    work.tick();
    if (!wing.geometry || !wing.mapping ||
        &wing.mapping->topology() != &wing.geometry->topology() || !a.chordwise || !a.spanwise ||
        !a.intervals || a.step <= 0 || exact(a.core_radius) <= 0 ||
        exact(a.core_radius) != exact(wing.radius))
        throw Code::InvalidInput;
    for (unsigned k = 0; k < 3; ++k)
        if (exact(a.wind[k]) != exact(wing.wind[k]))
            throw Code::StaleGeneration;
    const auto& top = wing.geometry->topology();
    const auto points = top.input().points;
    const auto faces = top.input().faces;
    const auto width = p1::checked_add(a.spanwise, 1);
    const auto start = p1::checked_product(a.chordwise, width);
    const auto count = p1::checked_product(p1::checked_add(a.intervals, 1), width);
    const auto bound = p1::checked_product(a.chordwise, a.spanwise);
    if (points.size() != p1::checked_add(start, count) || wing.rows.size() != bound ||
        faces.size() != p1::checked_add(bound, p1::checked_product(a.spanwise, a.intervals)) ||
        top.trailing().size() != a.spanwise)
        throw Code::StaleGeneration;
    if (derivative && (motion.size() != points.size() || circulation.size() != bound))
        throw Code::InvalidInput;
    auto left = limits.value.bytes;
    auto debit = [&](std::uint64_t n, std::uint64_t unit) {
        if (n > left / unit)
            throw Code::ResourceExceeded;
        left -= n * unit;
    };
    debit(count, 4 * sizeof(structure::PgTriple));
    debit(points.size(), sizeof(ad::Motion));
    debit(bound, sizeof(ad::Strength));
    debit(faces.size(), sizeof(ad::FaceTrace));
    AgeBalance out{};
    out.usage.reservation = take(ad::plan_p1(top.facets().size(), 0, count));
    p1::admit(out.usage.reservation, limits.induction.local.budget);
    ad::FixedScatterTerms::Cursor terms;
    if (replay) {
        if (replay->populate_bytes) {
            replay->terms.prepare_static(out.usage.reservation, *replay->populate_bytes);
            terms = ad::FixedScatterTerms::Cursor(replay->terms);
        } else
            terms = ad::FixedScatterTerms::Cursor(std::as_const(replay->terms));
    }
    std::vector<ad::Motion> fixed;
    std::vector<ad::Strength> strengths;
    std::vector<ad::FaceTrace> traces;
    fixed.reserve(points.size());
    strengths.reserve(wing.rows.size());
    traces.reserve(faces.size());
    for (const auto& point : points) {
        work.tick();
        if (point.id.value != fixed.size() || point.alias_of || point.map.value != a.key.patch ||
            point.map_version != a.key.generation)
            throw Code::StaleGeneration;
        if (derivative && motion[point.id.value].point != point.id)
            throw Code::StaleGeneration;
        fixed.push_back(
            {point.id, derivative ? motion[point.id.value].location : aero::Position{}});
    }
    // The age stencil below indexes rows, not generic point IDs. Reject a
    // valid but differently ordered mesh before using those offsets.
    for (std::size_t i = 0; i < faces.size(); ++i) {
        work.tick();
        const auto& face = faces[i];
        const auto* quad = std::get_if<aero::Quad>(&face.shape);
        const auto* band = std::get_if<aero::Wake>(&face.role);
        const auto u = i + i / a.spanwise;
        if (!quad || face.id.value != i ||
            (i < bound ? band != nullptr : !band || band->band.value != i % a.spanwise) ||
            quad->vertices != std::array{aero::PointId{u}, aero::PointId{u + 1},
                                         aero::PointId{u + 1 + width}, aero::PointId{u + width}})
            throw Code::StaleGeneration;
    }
    for (const auto& row : wing.rows) {
        work.tick();
        const auto id = row.station.face;
        if (id.value != strengths.size() || faces[id.value].id != id)
            throw Code::StaleGeneration;
        traces.push_back({id, ad::BoundColumn{{{id.value}, 1}}});
        if (derivative && circulation[id.value].face != id)
            throw Code::StaleGeneration;
        const auto change = derivative ? circulation[id.value].circulation : numeric::WordPair{};
        strengths.push_back({{id.value}, {{row.circulation, 0}, {}}, {change, {}}});
    }
    ad::steady_strips(top, stop, [&](aero::FaceId face, const aero::TrailingEdge& te) {
        work.tick();
        if (te.bound_face.value >= bound || face.value < bound || face.value >= faces.size())
            throw Code::StaleGeneration;
        traces.push_back({face, ad::ConstantWakeColumn{{{te.bound_face.value}, te.transfer}}});
    });
    out.velocity.resize(count);
    out.velocity_width.resize(count);
    out.residual.resize(count - width);
    out.width.resize(count - width);
    for (std::size_t i = 0; i < count; ++i) {
        work.tick();
        const ad::ScatterInput query{wing.geometry,
                                     {i},
                                     ad::SourceVertex{points[start + i].id},
                                     wing.radius,
                                     traces,
                                     strengths,
                                     fixed,
                                     {},
                                     ad::FixedRadius{},
                                     {}};
        const auto field = take(terms.scatter(query, limits.induction, stop));
        p1::combine(out.usage, field.usage);
        for (unsigned k = 0; k < 3; ++k) {
            const auto [u, r] = grid::read((derivative ? field.jvp : field.velocity)[k].real);
            out.velocity[i][k] = exact(derivative ? delta_wind[k] : a.wind[k]) + u;
            out.velocity_width[i][k] = r;
            if (i < width)
                continue;
            auto x = [&](std::size_t j) {
                return exact(derivative ? motion[start + j].location[k]
                                        : points[start + j].current[k]);
            };
            const auto prev = i - width;
            if (prev < width) {
                out.residual[prev][k] =
                    (x(i) - x(prev)) / a.step - (out.velocity[i][k] + out.velocity[prev][k]) / 2;
                out.width[prev][k] = (r + out.velocity_width[prev][k]) / 2;
            } else {
                out.residual[prev][k] =
                    (3 * x(i) - 4 * x(prev) + x(prev - width)) / (2 * a.step) - out.velocity[i][k];
                out.width[prev][k] = r;
            }
        }
    }
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code c) {
    return std::unexpected(Failure(c, "j1.free_age"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.free_age"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "j1.free_age"));
}
} // namespace
numeric::Result<AgeBalance> free_age_balance(const ad::WingSolution& wing, const Conditions& a,
                                             const TangentLimits& limits,
                                             const std::stop_token& stop) noexcept {
    return transport(wing, a, limits, stop, false, {}, {}, {});
}
numeric::Result<AgeBalance> detail::age_action(const ad::WingSolution& wing, const Conditions& a,
                                               const TangentLimits& limits,
                                               std::span<const ad::PointVariation> motion,
                                               std::span<const ad::WingRowVariation> circulation,
                                               const std::stop_token& stop,
                                               const aero::Position& delta_wind) noexcept {
    return transport(wing, a, limits, stop, true, motion, circulation, delta_wind);
}
numeric::Result<AgeBalance>
detail::age_action(const ad::WingSolution& wing, const Conditions& a, const TangentLimits& limits,
                   std::span<const ad::PointVariation> motion,
                   std::span<const ad::WingRowVariation> circulation, const std::stop_token& stop,
                   const aero::Position& delta_wind, ad::StaticReplay terms) noexcept {
    return transport(wing, a, limits, stop, true, motion, circulation, delta_wind, terms);
}
} // namespace uvlas::coupled::j1
