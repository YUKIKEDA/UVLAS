#include "numeric/arnoldi.hpp"

#include <Spectra/GenEigsSolver.h>
#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::numeric {
namespace {
using Complex = std::complex<double>;
using Count = std::uint64_t;
using Size = Eigen::Index;
using ResultSet = std::expected<ArnoldiCandidates, ArnoldiFailure>;
Count times(Count a, Count b) {
    if (a && b > std::numeric_limits<Count>::max() / a)
        throw Code::ResourceExceeded;
    return a * b;
}
Count plus(Count a, Count b) {
    if (a > std::numeric_limits<Count>::max() - b)
        throw Code::ResourceExceeded;
    return a + b;
}
void plan(std::size_t n, const ArnoldiRequest& r, ArnoldiLimits limits, ArnoldiDiagnostics& d) {
    if (!std::isfinite(r.tolerance))
        throw Code::Nonfinite;
    if (n < 3 || r.initial.size() != n || r.nev < 1 || r.nev > n - 2 || r.ncv < r.nev + 2 ||
        r.ncv > n || !r.iterations || r.tolerance <= 0)
        throw Code::InvalidInput;
    const auto count = r.nev + 1;
    if (n > limits.order || count > limits.candidates || r.ncv > limits.ncv ||
        r.iterations > limits.iterations || !std::in_range<Size>(n) ||
        r.iterations >= static_cast<Count>(std::numeric_limits<Size>::max()))
        throw Code::ResourceExceeded;
    // All matrices must also fit the signed indexing used by Eigen.
    if (!std::in_range<Size>(times(n, r.ncv)) ||
        !std::in_range<Size>(times(plus(r.iterations, 1), plus(r.ncv, 1))))
        throw Code::ResourceExceeded;
    d.bytes = plus(times(n, sizeof(double)),
                   times(count, plus(sizeof(RitzCandidate) + sizeof(unsigned char),
                                     times(n, sizeof(Complex)))));
    // Estimate the real Krylov basis and restart copy, complex returned
    // vectors, reduced eigensolve, restart rotations and vector scratch.
    const Count basis = times(2 * sizeof(double), times(n, r.ncv));
    const Count vectors = times(sizeof(Complex), times(n, count));
    const Count small = times(16 * sizeof(Complex), times(r.ncv, r.ncv));
    const Count scratch = times(16 * sizeof(Complex), n);
    d.backend_estimate_bytes = plus(plus(basis, vectors), plus(small, scratch));
    if (d.bytes > limits.bytes || d.backend_estimate_bytes > limits.backend_estimate_bytes ||
        d.bytes > limits.combined_bytes ||
        d.backend_estimate_bytes > limits.combined_bytes - d.bytes)
        throw Code::ResourceExceeded;
}
struct Adapter {
    using Scalar = double;
    const ScaledAction& op;
    const ArnoldiRequest& request;
    const std::size_t n;
    ActionQuota& quota;
    ArnoldiDiagnostics& diagnostics;
    std::optional<Failure>& failure;
    const std::stop_token& stop;
    Size rows() const noexcept {
        return static_cast<Size>(n);
    }
    Size cols() const noexcept {
        return rows();
    }
    void inspect() const noexcept {
        if (failure)
            return;
        if (stop.stop_requested())
            failure.emplace(Code::Cancelled, "arnoldi.stop");
        else if (op.stamp() != request.stamp || op.order() != n)
            failure.emplace(Code::StaleGeneration, "arnoldi.stamp");
    }
    void perform_op(const double* data, double* output) const noexcept {
        const std::span<const double> x(data, n);
        const std::span<double> y(output, n);
        inspect();
        if (!failure && quota.used >= quota.allowed)
            failure.emplace(Code::ResourceExceeded, "arnoldi.actions");
        auto finite = [](double z) { return std::isfinite(z); };
        if (!failure && !std::ranges::all_of(x, finite))
            failure.emplace(Code::Nonfinite, "arnoldi.input");
        if (!failure) {
            ++quota.used;
            ++diagnostics.actions;
            std::ranges::fill(y, std::numeric_limits<double>::quiet_NaN());
            const auto result = op.apply(x, y, stop);
            if (!result)
                failure = result.error();
            inspect();
            if (!failure && !std::ranges::all_of(y, finite))
                failure.emplace(Code::Nonfinite, "arnoldi.output");
            // Spectra normalizes A*v0, not v0, during init().
            if (!failure && diagnostics.actions == 1) {
                const double norm = Eigen::Map<const Eigen::VectorXd>(output, rows()).norm();
                if (!(norm > 0) || !std::isfinite(norm))
                    failure.emplace(Code::EigenCoverageUnresolved, "arnoldi.initial_image");
            }
        }
        // The backend callback cannot report errors. Never call the real
        // operator again, and discard all backend results on this path.
        if (failure) {
            std::ranges::fill(y, 0.);
            y[0] = 1.;
        }
    }
};
void seed(ArnoldiCandidates& out, const ArnoldiRequest& r, const std::stop_token& stop) {
    boost::hash2::sha2_256 digest;
    double norm = 0;
    for (double x : r.initial) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (!std::isfinite(x))
            throw Code::Nonfinite;
        norm = std::hypot(norm, x);
        const auto word = std::bit_cast<std::uint64_t>(x);
        std::array<unsigned char, 8> bytes{};
        for (unsigned j = 0; j < 8; ++j)
            bytes[j] = static_cast<unsigned char>(word >> (8 * j));
        digest.update(bytes.data(), bytes.size());
    }
    if (norm == 0)
        throw Code::InvalidInput;
    const double native =
        Eigen::Map<const Eigen::VectorXd>(r.initial.data(), static_cast<Size>(r.initial.size()))
            .norm();
    if (!std::isfinite(norm) || !std::isfinite(native) ||
        native < std::numeric_limits<double>::min() * 10)
        throw Code::PrecisionUnresolved;
    out.initial_norm = norm;
    std::ranges::copy(digest.result(), out.initial_sha256.begin());
    out.initial.assign(r.initial.begin(), r.initial.end());
}
void finite(Complex z) {
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
        throw Code::Nonfinite;
}
void collect(std::vector<RitzCandidate>& pairs, std::vector<unsigned char>& matched,
             const Eigen::VectorXcd& values, const Eigen::MatrixXcd& vectors,
             const std::stop_token& stop) {
    const auto count = matched.size() - 1;
    std::optional<std::size_t> unpaired;
    for (std::size_t i = 0; i < count; ++i) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        const auto k = static_cast<Size>(i);
        auto& pair = pairs[i];
        pair.value = values[k];
        finite(pair.value);
        auto& z = pair.vector;
        double norm = 0;
        std::size_t pivot = 0;
        for (std::size_t j = 0; j < z.size(); ++j) {
            z[j] = vectors(static_cast<Size>(j), k);
            finite(z[j]);
            norm = std::hypot(norm, std::abs(z[j]));
            if (std::abs(z[j]) > std::abs(z[pivot]))
                pivot = j;
        }
        if (!(norm > 0) || !std::isfinite(norm))
            throw Code::PrecisionUnresolved;
        const double a = std::abs(z[pivot]);
        const auto phase = std::conj(z[pivot]) / a;
        for (auto& v : z) {
            v = (v / norm) * phase;
            finite(v);
        }
        z[pivot] = {a / norm, 0};
    }
    // Use exact conjugates of the real Schur blocks. A near-real root
    // is never clamped to the real axis to fit a requested count.
    for (std::size_t i = 0; i < count; ++i) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (matched[i] || pairs[i].value.imag() == 0)
            continue;
        for (std::size_t j = i + 1; j < count; ++j)
            if (!matched[j] && pairs[j].value == std::conj(pairs[i].value)) {
                matched[i] = matched[j] = 1;
                break;
            }
        if (!matched[i]) {
            if (unpaired || std::abs(pairs[i].value) != std::abs(pairs[count - 1].value))
                throw Code::EigenCoverageUnresolved;
            unpaired = i;
        }
    }
    if (unpaired) {
        const auto& source = pairs[*unpaired];
        auto& extra = pairs.back();
        extra.value = std::conj(source.value);
        extra.added_conjugate = true;
        std::ranges::transform(source.vector, extra.vector.begin(),
                               [](Complex z) { return std::conj(z); });
    } else
        pairs.pop_back();
    std::ranges::sort(pairs, [](const auto& a, const auto& b) {
        return a.value.real() != b.value.real() ? a.value.real() < b.value.real()
                                                : a.value.imag() < b.value.imag();
    });
}
} // namespace
ResultSet largest_magnitude(const ScaledAction& op, const ArnoldiRequest& r, ArnoldiLimits limits,
                            ActionQuota& quota, const std::stop_token& stop) noexcept {
    ArnoldiDiagnostics d{r.nev, r.ncv, {}, {}, {}, 0, 0, 0, 0};
    std::optional<Failure> failure;
    auto reject = [&](Code c) -> ResultSet {
        return std::unexpected(ArnoldiFailure{failure.value_or(Failure(c, "arnoldi.largest")), d});
    };
    try {
        const auto n = op.order();
        Adapter adapter{op, r, n, quota, d, failure, stop};
        adapter.inspect();
        if (failure)
            return reject(failure->code);
        plan(n, r, limits, d);
        if (quota.used >= quota.allowed)
            throw Code::ResourceExceeded;
        ArnoldiCandidates out{r.stamp, {}, r.nev, r.ncv, r.iterations, r.tolerance, 0, {}, {}, {}};
        seed(out, r, stop);
        out.candidates.resize(r.nev + 1);
        for (auto& item : out.candidates)
            item.vector.resize(n);
        std::vector<unsigned char> matched(r.nev + 1);
        Spectra::GenEigsSolver<Adapter> solver(adapter, static_cast<Size>(r.nev),
                                               static_cast<Size>(r.ncv));
        ++d.attempts;
        solver.init(out.initial.data());
        d.backend_actions = static_cast<Count>(solver.num_operations());
        if (failure)
            return reject(failure->code);
        const auto count = solver.compute(Spectra::SortRule::LargestMagn,
                                          static_cast<Size>(r.iterations), r.tolerance);
        d.backend_iterations = static_cast<Count>(solver.num_iterations());
        d.backend_actions = static_cast<Count>(solver.num_operations());
        adapter.inspect();
        if (failure)
            return reject(failure->code);
        d.converged = static_cast<std::size_t>(count);
        if (solver.info() != Spectra::CompInfo::Successful || *d.converged != r.nev)
            throw Code::EigenCoverageUnresolved;
        const auto values = solver.eigenvalues();
        const auto vectors = solver.eigenvectors();
        if (values.size() != static_cast<Size>(r.nev) || vectors.cols() != values.size() ||
            vectors.rows() != adapter.rows())
            throw Code::EigenCoverageUnresolved;
        collect(out.candidates, matched, values, vectors, stop);
        adapter.inspect();
        if (failure)
            return reject(failure->code);
        out.diagnostics = d;
        return out;
    } catch (Code c) {
        return reject(c);
    } catch (const std::bad_alloc&) {
        return reject(Code::ResourceExceeded);
    } catch (const std::length_error&) {
        return reject(Code::ResourceExceeded);
    } catch (...) {
        return reject(Code::FactorizationFailed);
    }
}
Result<PairCheck> check_right_ritz(const PhysicalAction& op, const ArnoldiCandidates& batch,
                                   std::size_t index, std::span<const double> diagonal,
                                   double multiplier, PairAccuracy accuracy, PairLimits limits,
                                   ActionQuota& quota, const std::stop_token& stop) noexcept try {
    if (limits.residual)
        limits.residual->reset();
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (batch.stamp != op.stamp())
        throw Code::StaleGeneration;
    if (index >= batch.candidates.size())
        throw Code::InvalidInput;
    const auto& item = batch.candidates[index];
    const auto n = item.vector.size();
    if (n == 0 || op.order() != n || diagonal.size() != n)
        throw Code::InvalidInput;
    if (n > limits.order || n > limits.bytes / sizeof(Multiplier))
        throw Code::ResourceExceeded;
    limits.bytes -= n * sizeof(Multiplier);
    const auto restore = [](Complex value, double scale) {
        if (!(scale > 0) || !std::isfinite(scale))
            throw Code::InvalidInput;
        const auto real = two_product(value.real(), scale);
        if (!real)
            throw real.error();
        const auto imag = two_product(value.imag(), scale);
        if (!imag)
            throw imag.error();
        return Multiplier{*real, *imag};
    };
    const auto lambda = restore(item.value, multiplier);
    std::vector<Multiplier> phi;
    phi.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        phi.push_back(restore(item.vector[i], diagonal[i]));
    }
    return check_eigenpair(op, {batch.stamp, PairSide::Right, lambda, phi, diagonal, multiplier},
                           accuracy, limits, quota, stop);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code c) {
    return std::unexpected(Failure(c, "ritz.restore"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "ritz.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "ritz.size"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "ritz.restore"));
}
} // namespace uvlas::numeric
