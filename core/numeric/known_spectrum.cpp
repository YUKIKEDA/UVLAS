#include "numeric/known_spectrum.hpp"

#include "numeric/mass_mac.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::numeric {
namespace {
using Q = boost::multiprecision::cpp_rational;
using Indices = std::vector<std::size_t>;
struct Work {
    const std::stop_token& stop;
    std::uint64_t remaining;
    void charge(std::uint64_t amount = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (amount > remaining)
            throw Code::ResourceExceeded;
        remaining -= amount;
    }
};
struct Root {
    Q real, imag, norm2;
};
Q exact(WordPair x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Code::Nonfinite;
    return Q(x.hi) + Q(x.lo);
}
Root unpack(Multiplier v) {
    const Q x = exact(v.real), y = exact(v.imag);
    return {x, y, x * x + y * y};
}
struct Window {
    Q absolute, relative;
    [[nodiscard]] bool accepts(const Root& a, const Root& b) const {
        // EIG-04 in physical coordinates: distance <= A + b*sqrt(M).
        // Compare the nonnegative radical without rounding either norm.
        const Q x = a.real - b.real, y = a.imag - b.imag;
        const auto& m = std::max(a.norm2, b.norm2);
        const Q excess = x * x + y * y - absolute * absolute - relative * relative * m;
        return excess <= 0 || excess * excess <= 4 * absolute * absolute * relative * relative * m;
    }
};
RootDiagnostic diagnose(const Root& r, std::optional<Growth> interval) {
    const auto kind = r.imag != 0  ? RootKind::Oscillatory
                      : r.real < 0 ? RootKind::NegativeReal
                      : r.real > 0 ? RootKind::PositiveReal
                                   : RootKind::Zero;
    RootDiagnostic d{kind, GrowthSign::Unresolved, r.real == 1 && r.imag == 0};
    if (!interval)
        return d;
    const auto [rate, error] = *interval;
    if (!std::isfinite(rate) || !std::isfinite(error))
        throw Code::Nonfinite;
    if (error < 0 || r.norm2 == 0)
        throw Code::InvalidInput;
    // A zero-containing interval is unresolved, including either endpoint.
    if (rate > error)
        d.growth = GrowthSign::Growing;
    if (rate < -error)
        d.growth = GrowthSign::Decaying;
    if ((d.growth == GrowthSign::Growing && r.norm2 <= 1) ||
        (d.growth == GrowthSign::Decaying && r.norm2 >= 1))
        throw Code::PrecisionUnresolved;
    return d;
}
class Matching {
public:
    Matching(std::size_t n, Work& work) : n_(n), work_(work) {
        if (n != 0 && n > std::numeric_limits<std::size_t>::max() / n)
            throw Code::ResourceExceeded;
        work.charge(n * n);
        edge_.resize(n * n);
    }
    void allow(std::size_t i, std::size_t j) {
        edge_[i * n_ + j] = 1;
    }
    // Breadth-first alternating paths avoid recursion. A first-fit
    // selection can lose an otherwise complete matching near a crossing.
    [[nodiscard]] Indices match(Code failure) const {
        Indices owner(n_, n_), target(n_, n_), parent(n_), queue;
        queue.reserve(n_);
        for (std::size_t start = 0; start < n_; ++start) {
            std::ranges::fill(parent, n_);
            queue.clear();
            queue.push_back(start);
            std::size_t free = n_;
            for (std::size_t k = 0; k < queue.size() && free == n_; ++k) {
                work_.charge(n_);
                const auto row = queue[k];
                for (std::size_t j = 0; j < n_; ++j) {
                    if (edge_[row * n_ + j] == 0 || parent[j] != n_)
                        continue;
                    parent[j] = row;
                    if (owner[j] == n_) {
                        free = j;
                        break;
                    }
                    queue.push_back(owner[j]);
                }
            }
            if (free == n_)
                throw failure;
            while (free != n_) {
                const auto row = parent[free];
                owner[free] = row;
                free = std::exchange(target[row], free);
            }
        }
        return target;
    }
    [[nodiscard]] std::vector<RootGroup> groups() const {
        const auto target = match(Code::EigenCoverageUnresolved);
        // Contract a perfect matching. Exactly the alternating cycles
        // are interchangeable. A one-way edge cannot merge two groups.
        std::vector<std::uint8_t> reach(n_ * n_);
        for (std::size_t i = 0; i < n_; ++i) {
            work_.charge(n_);
            for (std::size_t j = 0; j < n_; ++j)
                reach[i * n_ + j] = edge_[i * n_ + target[j]];
        }
        for (std::size_t k = 0; k < n_; ++k) {
            work_.charge(n_);
            for (std::size_t i = 0; i < n_; ++i)
                if (reach[i * n_ + k] != 0) {
                    work_.charge(n_);
                    for (std::size_t j = 0; j < n_; ++j)
                        reach[i * n_ + j] |= reach[k * n_ + j];
                }
        }
        std::vector<RootGroup> result;
        std::vector<std::uint8_t> used(n_);
        for (std::size_t i = 0; i < n_; ++i) {
            if (used[i] != 0)
                continue;
            work_.charge(n_);
            auto& group = result.emplace_back();
            for (std::size_t j = i; j < n_; ++j)
                if (reach[i * n_ + j] != 0 && reach[j * n_ + i] != 0) {
                    group.reference.push_back(j);
                    group.observed.push_back(target[j]);
                    used[j] = 1;
                }
            std::ranges::sort(group.observed);
        }
        return result;
    }

private:
    std::size_t n_;
    Work& work_;
    std::vector<std::uint8_t> edge_;
};
std::size_t pairs(const std::vector<Root>& roots, const Window& window, Code failure, Work& work) {
    Indices upper, lower;
    for (std::size_t i = 0; i < roots.size(); ++i) {
        if (roots[i].imag > 0)
            upper.push_back(i);
        if (roots[i].imag < 0)
            lower.push_back(i);
    }
    if (upper.size() != lower.size())
        throw failure;
    Matching conjugates(upper.size(), work);
    for (std::size_t i = 0; i < upper.size(); ++i) {
        work.charge(lower.size());
        auto conjugate = roots[upper[i]];
        conjugate.imag = -conjugate.imag;
        for (std::size_t j = 0; j < lower.size(); ++j)
            if (window.accepts(conjugate, roots[lower[j]]))
                conjugates.allow(i, j);
    }
    static_cast<void>(conjugates.match(failure));
    return upper.size();
}
} // namespace
Result<SpectrumComparison> compare_known_spectrum(std::span<const Multiplier> reference,
                                                  std::span<const SearchRoot> observed,
                                                  Association policy, SearchLimits limits,
                                                  const std::stop_token& stop) noexcept try {
    Work work{stop, limits.actions};
    work.charge(0);
    const auto [scale, a, b] = policy;
    if (!std::isfinite(scale) || !std::isfinite(a) || !std::isfinite(b))
        throw Code::Nonfinite;
    if (scale <= 0 || a < 0 || b < 0)
        throw Code::InvalidInput;
    const auto n = reference.size();
    if (n != observed.size())
        throw Code::EigenCoverageUnresolved;
    if (n > limits.roots || (n != 0 && n > limits.actions / n))
        throw Code::ResourceExceeded;
    const Window window{Q(scale) * Q(a), Q(b)};
    SpectrumComparison out{policy, {}, {}, {}, {}, 0};
    std::vector<Root> left, right;
    for (std::size_t i = 0; i < n; ++i) {
        work.charge();
        left.push_back(unpack(reference[i]));
        right.push_back(unpack(observed[i].value));
        out.diagnostics.push_back(diagnose(right.back(), observed[i].growth));
    }
    const auto expected = pairs(left, window, Code::InvalidInput, work);
    if (pairs(right, window, Code::EigenCoverageUnresolved, work) != expected)
        throw Code::EigenCoverageUnresolved;
    Matching graph(n, work);
    for (std::size_t i = 0; i < n; ++i) {
        work.charge(n);
        for (std::size_t j = 0; j < n; ++j)
            if (window.accepts(left[i], right[j]))
                graph.allow(i, j);
    }
    out.groups = graph.groups();
    out.reference.assign(reference.begin(), reference.end());
    out.observed.assign(observed.begin(), observed.end());
    work.charge(0);
    out.actions = limits.actions - work.remaining;
    return out;
} catch (Code c) {
    return std::unexpected(Failure(c, "eigen.compare_known"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.compare_known"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.compare_known"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "eigen.compare_known"));
}
Result<std::vector<RootGroup>>
mass_mac_groups(std::span<const ModeSamples> previous, std::span<const ModeSamples> current,
                std::uint64_t layout, std::span<const WordPair> masses,
                const boost::multiprecision::cpp_rational& minimum, SearchLimits limits,
                const std::stop_token& stop) noexcept try {
    Work work{stop, limits.actions};
    work.charge(0);
    const auto n = previous.size();
    if (!n || masses.empty() || minimum < 0 || minimum > 1)
        throw Code::InvalidInput;
    if (n != current.size())
        throw Code::EigenCoverageUnresolved;
    if (n > limits.roots || masses.size() > limits.actions / n)
        throw Code::ResourceExceeded;
    Matching graph(n, work);
    auto norms = [&](std::span<const ModeSamples> modes) {
        std::vector<Q> result;
        result.reserve(n);
        for (const auto& mode : modes) {
            if (mode.layout != layout)
                throw Code::StaleGeneration;
            if (mode.components.size() != masses.size())
                throw Code::InvalidInput;
            Q sum{};
            for (std::size_t k = 0; k < masses.size(); ++k) {
                work.charge();
                const Q weight = exact(masses[k]);
                if (weight <= 0)
                    throw Code::InvalidInput;
                sum += weight * unpack(mode.components[k]).norm2;
            }
            if (sum == 0)
                throw Code::EigenCoverageUnresolved;
            result.push_back(std::move(sum));
        }
        return result;
    };
    const auto left = norms(previous), right = norms(current);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            Q x{}, y{};
            for (std::size_t k = 0; k < masses.size(); ++k) {
                work.charge();
                const auto a = previous[i].components[k], b = current[j].components[k];
                const Q ar = exact(a.real), ai = exact(a.imag), br = exact(b.real),
                        bi = exact(b.imag);
                const Q weight = exact(masses[k]);
                x += weight * (ar * br + ai * bi);
                y += weight * (ar * bi - ai * br);
            }
            if (x * x + y * y >= minimum * left[i] * right[j])
                graph.allow(i, j);
        }
    }
    return graph.groups();
} catch (Code code) {
    return std::unexpected(Failure(code, "eigen.mass_mac"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.mass_mac"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.mass_mac"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "eigen.mass_mac"));
}
Result<std::vector<RootGroup>> mass_mac_groups(std::span<const MassField> previous,
                                               std::span<const MassField> current, const Q& minimum,
                                               SearchLimits limits, std::uint64_t bits,
                                               const std::stop_token& stop) noexcept try {
    Work work{stop, limits.actions};
    work.charge(0);
    const auto n = previous.size();
    if (!n || previous.front().real.empty() || minimum < 0 || minimum > 1)
        throw Code::InvalidInput;
    if (n != current.size())
        throw Code::EigenCoverageUnresolved;
    const auto columns = previous.front().real.size();
    if (n > limits.roots || n > limits.actions / n || columns > limits.actions / n)
        throw Code::ResourceExceeded;
    auto check = [bits](const Q& x) {
        if (boost::multiprecision::msb(denominator(x)) >= bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= bits))
            throw Code::ResourceExceeded;
    };
    check(minimum);
    for (auto side : {previous, current})
        for (const auto& mode : side)
            for (auto field : {mode.real, mode.imag, mode.mass_real, mode.mass_imag}) {
                if (field.size() != columns)
                    throw Code::InvalidInput;
                for (const auto& row : field) {
                    work.charge();
                    for (const auto& v : row)
                        check(v);
                }
            }
    auto dot = [&](const MassField& a, const MassField& b) {
        Q x{}, y{};
        for (std::size_t k = 0; k < columns; ++k)
            for (unsigned j = 0; j < 3; ++j) {
                work.charge();
                const auto& ar = a.real[k][j];
                const auto& ai = a.imag[k][j];
                const auto& br = b.mass_real[k][j];
                const auto& bi = b.mass_imag[k][j];
                x += ar * br + ai * bi;
                y += ar * bi - ai * br;
                check(x);
                check(y);
            }
        return std::pair{std::move(x), std::move(y)};
    };
    auto norms = [&](std::span<const MassField> modes) {
        std::vector<Q> values;
        values.reserve(n);
        for (const auto& mode : modes) {
            auto [x, y] = dot(mode, mode);
            if (y != 0 || x < 0)
                throw Code::InvalidInput;
            if (x == 0)
                throw Code::EigenCoverageUnresolved;
            values.push_back(std::move(x));
        }
        return values;
    };
    const auto left = norms(previous), right = norms(current);
    Matching graph(n, work);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            const auto [x, y] = dot(previous[i], current[j]);
            const auto [u, v] = dot(current[j], previous[i]);
            const Q numerator2 = x * x + y * y, denominator2 = left[i] * right[j];
            check(numerator2);
            check(denominator2);
            const Q threshold = minimum * denominator2;
            check(threshold);
            if (x != u || y != -v || numerator2 > denominator2)
                throw Code::InvalidInput;
            if (numerator2 >= threshold)
                graph.allow(i, j);
        }
    return graph.groups();
} catch (Code code) {
    return std::unexpected(Failure(code, "eigen.consistent_mac"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.consistent_mac"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.consistent_mac"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "eigen.consistent_mac"));
}
} // namespace uvlas::numeric
