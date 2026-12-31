#include "io/flutter_conjugates.hpp"

#include "structure/pg_chart_detail.hpp"

#include <cmath>

namespace uvlas::io {
namespace {
using namespace structure::chart_detail;
using numeric::Code;
struct ExactComplex {
    Rational x, y;
};
ExactComplex exact(numeric::Multiplier m, Work& work) {
    auto scalar = [&](numeric::WordPair w) {
        if (!std::isfinite(w.hi) || !std::isfinite(w.lo))
            throw Code::Nonfinite;
        Rational x = Rational(w.hi) + Rational(w.lo);
        work.check(x);
        return x;
    };
    return {scalar(m.real), scalar(m.imag)};
}
ExactComplex product(const ExactComplex& a, const ExactComplex& b, Work& work) {
    ExactComplex p{a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x};
    work.check(p.x);
    work.check(p.y);
    return p;
}
bool nonzero(const ExactComplex& v) {
    return v.x != 0 || v.y != 0;
}
// For a common nonzero component r compare conj(a_j)*b_r to
// conj(a_r)*b_j. No division, phase convention or new normalization.
bool directions(const numeric::PairCheck& a, const numeric::PairCheck& b, Work& work) {
    ExactComplex ar{}, br{};
    bool match = true;
    for (std::size_t j = 0; j < a.vector.size(); ++j) {
        auto u = exact(a.vector[j], work);
        u.y = -u.y;
        const auto v = exact(b.vector[j], work);
        if (!nonzero(ar)) {
            if (nonzero(u) && nonzero(v)) {
                ar = std::move(u);
                br = v;
            } else if (nonzero(u) != nonzero(v))
                match = false;
            continue;
        }
        const auto l = product(u, br, work);
        const auto r = product(ar, v, work);
        if (l.x != r.x || l.y != r.y)
            match = false;
    }
    return match && nonzero(ar);
}
} // namespace
numeric::Result<ConjugateInventory> inspect_conjugates(std::span<const CheckedMode> roots,
                                                       Work& work) noexcept try {
    work.charge();
    if (roots.empty())
        throw Code::InvalidInput;
    const auto& first = roots.front().pair;
    const auto n = first.vector.size();
    if (!n)
        throw Code::InvalidInput;
    if (roots.size() > work.cap.rows || n > work.cap.nonzeros / roots.size())
        throw Code::ResourceExceeded;
    // At most one family and one retained index per input. Count first so
    // the two member lists allocate exactly their own multiplicities.
    work.reserve<ConjugateFamily>(roots.size());
    work.reserve<std::size_t>(roots.size());
    Work scratch = work;
    storage<ExactComplex>(scratch, roots.size(), 2);
    storage<ExactComplex>(scratch, 6, 2);
    scratch.reserve<char>(roots.size());
    std::vector<ExactComplex> values;
    values.reserve(roots.size());
    std::size_t real = 0;
    for (const auto& root : roots) {
        const auto& p = root.pair;
        if (!std::isfinite(p.multiplier))
            throw Code::Nonfinite;
        if (p.stamp != first.stamp || p.side != numeric::PairSide::Right || p.vector.size() != n ||
            p.diagonal.size() != n || p.multiplier != first.multiplier)
            throw Code::StaleGeneration;
        for (std::size_t j = 0; j < n; ++j) {
            scratch.charge();
            const auto& entry = p.vector[j];
            if (!std::isfinite(entry.real.hi) || !std::isfinite(entry.real.lo) ||
                !std::isfinite(entry.imag.hi) || !std::isfinite(entry.imag.lo) ||
                !std::isfinite(p.diagonal[j]))
                throw Code::Nonfinite;
            if (p.diagonal[j] != first.diagonal[j] || p.diagonal[j] <= 0)
                throw Code::StaleGeneration;
        }
        values.push_back(exact(p.eigenvalue, scratch));
        real += values.back().y == 0;
    }
    ConjugateInventory out;
    out.real.reserve(real);
    out.nonreal.reserve(roots.size() - real);
    std::vector<char> seen(roots.size());
    for (std::size_t i = 0; i < roots.size(); ++i) {
        scratch.charge();
        if (seen[i])
            continue;
        const auto& a = values[i];
        if (a.y == 0) {
            out.real.push_back(i);
            continue;
        }
        auto members = [&](auto accept) {
            for (std::size_t j = i; j < values.size(); ++j) {
                scratch.charge();
                if (!seen[j] && a.x == values[j].x && abs(a.y) == abs(values[j].y))
                    accept(j, values[j].y > 0);
            }
        };
        std::size_t up = 0, down = 0;
        members([&](std::size_t, bool upper) { ++(upper ? up : down); });
        auto& family = out.nonreal.emplace_back();
        family.positive.reserve(up);
        family.negative.reserve(down);
        members([&](std::size_t j, bool upper) {
            (upper ? family.positive : family.negative).push_back(j);
            seen[j] = 1;
        });
        if (up == 1 && down == 1 &&
            directions(roots[family.positive.front()].pair, roots[family.negative.front()].pair,
                       scratch))
            family.direction = DirectionEvidence::ExactConjugate;
    }
    work.actions = scratch.actions;
    return out;
} catch (Code c) {
    return std::unexpected(numeric::Failure(c, "flutter.conjugates"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "flutter.conjugates"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "flutter.conjugates"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "flutter.conjugates"));
}
} // namespace uvlas::io
