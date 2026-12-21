#include "aero/kinematics.hpp"

#include "aero/exact.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::aero {
namespace {
using numeric::Code;
using numeric::Failure;
using numeric::Index;

void poll(std::stop_token stop) {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "aero.kinematics");
}
template <std::size_t N>
[[noreturn]] void fail(const char (&operation)[N], PointId id, std::size_t axis) {
    Failure f(Code::InvalidInput, operation);
    f.id = numeric::PhysicalId{id.value};
    f.component = static_cast<Index>(axis);
    throw f;
}
detail::Integer finite(numeric::WordPair value) {
    if (!std::isfinite(value.hi) || !std::isfinite(value.lo))
        throw Failure(Code::Nonfinite, "aero.motion.word");
    return detail::exact(value);
}
bool equal(const Derivative& a, const Derivative& b) {
    return a.column == b.column && finite(a.coefficient) == finite(b.coefficient);
}
} // namespace

Motion Kinematics::motion() const& noexcept {
    return {dofs_, offsets_, jacobian_, explicit_rate_, assertions_};
}

numeric::Result<Velocity> Kinematics::velocity(Index row) const& noexcept {
    if (row < 0 || static_cast<std::size_t>(row) >= rows_.size())
        return std::unexpected(Failure(Code::InvalidInput, "aero.velocity.row"));
    const auto& packed = rows_[static_cast<std::size_t>(row)];
    return Velocity{packed.sign, packed.first,
                    std::span(limbs_).subspan(packed.offset, packed.count)};
}

numeric::Result<Kinematics::Owner> Kinematics::check(Topology::Owner topology, Motion input,
                                                     std::stop_token stop) noexcept try {
    poll(stop);
    if (!topology)
        throw Failure(Code::InvalidInput, "aero.motion.topology");
    const auto points = topology->input().points;
    constexpr auto limit = static_cast<std::size_t>(std::numeric_limits<Index>::max());
    if (points.size() > limit / 3 / sizeof(Packed) || input.dofs.size() > limit / sizeof(Dof) ||
        input.jacobian.size() > limit / sizeof(Derivative))
        throw Failure(Code::ResourceExceeded, "aero.motion.size");
    const auto n = points.size() * 3;
    if (input.explicit_rate.size() != points.size() || input.offsets.size() != n + 1 ||
        input.offsets.front() != 0 ||
        input.offsets.back() != static_cast<Index>(input.jacobian.size()) ||
        !std::ranges::is_sorted(input.offsets) ||
        (!input.assertions.empty() && input.assertions.size() != n))
        throw Failure(Code::InvalidInput, "aero.motion.shape");
    auto owner = std::shared_ptr<Kinematics>(new Kinematics);
    auto& out = *owner;
    out.topology_ = std::move(topology);
    out.dofs_.assign(input.dofs.begin(), input.dofs.end());
    out.offsets_.assign(input.offsets.begin(), input.offsets.end());
    out.jacobian_.assign(input.jacobian.begin(), input.jacobian.end());
    out.explicit_rate_.assign(input.explicit_rate.begin(), input.explicit_rate.end());
    out.rows_.resize(n);
    for (std::size_t i = 0; i < out.dofs_.size(); ++i) {
        poll(stop);
        if (i && out.dofs_[i].id <= out.dofs_[i - 1].id)
            throw Failure(Code::InvalidInput, "aero.motion.layout");
        (void)finite(out.dofs_[i].velocity);
    }
    const auto row = [&](std::size_t i) {
        const auto start = out.offsets_[i];
        return std::span(out.jacobian_)
            .subspan(static_cast<std::size_t>(start),
                     static_cast<std::size_t>(out.offsets_[i + 1] - start));
    };

    // A single exact accumulation per owner. Only magnitude limbs are shifted.
    std::vector<std::pair<PointId, std::size_t>> canonical;
    for (std::size_t p = 0; p < points.size(); ++p) {
        poll(stop);
        if (points[p].alias_of)
            continue;
        canonical.emplace_back(points[p].id, p);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto i = 3 * p + axis;
            detail::Integer sum =
                finite(out.explicit_rate_[p][axis]) * (detail::Integer{1} << 2148);
            std::optional<DofId> previous;
            for (const auto& term : row(i)) {
                poll(stop);
                const auto coefficient = finite(term.coefficient);
                const auto it = std::ranges::lower_bound(out.dofs_, term.column, {}, &Dof::id);
                if ((previous && *previous >= term.column) || it == out.dofs_.end() ||
                    it->id != term.column || coefficient == 0)
                    fail("aero.motion.column", points[p].id, axis);
                previous = term.column;
                sum += coefficient * finite(it->velocity);
            }
            Packed value{sum == 0 ? 0 : (sum > 0 ? 1 : -1), 0, 0, out.limbs_.size()};
            if (sum < 0)
                sum = -sum;
            while (sum != 0) {
                const auto limb = static_cast<std::uint32_t>(sum & 0xffffffffu);
                if (limb == 0 && value.count == 0)
                    ++value.first;
                else {
                    out.limbs_.push_back(limb);
                    ++value.count;
                }
                sum >>= 32;
            }
            out.rows_[i] = value;
        }
    }
    std::ranges::sort(canonical);
    for (std::size_t p = 0; p < points.size(); ++p) {
        poll(stop);
        const auto& point = points[p];
        if (!point.alias_of)
            continue;
        const auto it = std::lower_bound(canonical.begin(), canonical.end(),
                                         std::pair{*point.alias_of, std::size_t{0}});
        if (it == canonical.end() || it->first != *point.alias_of)
            fail("aero.motion.owner", point.id, 0);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto i = 3 * p + axis, j = 3 * it->second + axis;
            if (finite(out.explicit_rate_[p][axis]) !=
                    finite(out.explicit_rate_[it->second][axis]) ||
                !std::ranges::equal(row(i), row(j), equal))
                fail("aero.motion.alias", point.id, axis);
            out.rows_[i] = out.rows_[j];
        }
    }
    // Assertion views point into the completed, immutable limb pool.
    for (std::size_t i = 0; i < input.assertions.size(); ++i) {
        poll(stop);
        const auto& expected = input.assertions[i];
        const auto actual = out.velocity(static_cast<Index>(i)).value();
        if (expected.first != actual.first || expected.sign != actual.sign ||
            !std::ranges::equal(expected.limbs, actual.limbs))
            fail("aero.motion.velocity", points[i / 3].id, i % 3);
        out.assertions_.push_back(actual);
    }
    poll(stop);
    return Owner(std::move(owner));
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "aero.motion.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "aero.motion.size"));
} catch (const std::overflow_error&) {
    return std::unexpected(Failure(Code::PrecisionUnsupported, "aero.motion.exact"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "aero.motion"));
}
} // namespace uvlas::aero
