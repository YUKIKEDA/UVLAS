#pragma once
#include "numeric/failure.hpp"

#include <complex>
#include <concepts>
#include <functional>
#include <span>
#include <variant>
#include <vector>

namespace uvlas::numeric {
struct WordPair {
    double hi, lo;
};
// Exact identities in round-to-nearest binary64 with gradual underflow.
[[nodiscard]] Result<WordPair> two_sum(double a, double b) noexcept;
[[nodiscard]] Result<WordPair> two_product(double a, double b) noexcept;

template <class T>
concept Scalar = std::same_as<T, double> || std::same_as<T, std::complex<double>>;

struct Shape {
    Index rows, columns, stride;
};
template <Scalar T>
struct Binary64 {
    std::vector<T> hi;
};
template <Scalar T>
struct TwoWord {
    std::vector<T> hi, lo;
};

template <Scalar T>
class PrecisionBuffer {
public:
    // Copy finite column-major planes, including padding. A missing low
    // plane selects binary64. An explicitly empty low plane is still TwoWord.
    [[nodiscard]] static Result<PrecisionBuffer>
    make(Shape shape, Generation generation, std::span<const T> high,
         std::optional<std::span<const T>> low = std::nullopt) noexcept;
    [[nodiscard]] Result<PrecisionBuffer> add_correction(std::span<const T> delta,
                                                         Generation next) const noexcept;
    [[nodiscard]] Shape shape() const noexcept {
        return shape_;
    }
    [[nodiscard]] Generation generation() const noexcept {
        return generation_;
    }
    [[nodiscard]] bool retained() const noexcept {
        return std::holds_alternative<TwoWord<T>>(data_);
    }
    [[nodiscard]] std::span<const T> high() const& noexcept;
    [[nodiscard]] std::span<const T> high() const&& = delete;
    [[nodiscard]] std::span<const T> low() const& noexcept;
    [[nodiscard]] std::span<const T> low() const&& = delete;
    PrecisionBuffer(PrecisionBuffer&&) noexcept = default;
    PrecisionBuffer& operator=(PrecisionBuffer&&) noexcept = default;

private:
    using Storage = std::variant<Binary64<T>, TwoWord<T>>;
    PrecisionBuffer(Shape shape, Generation generation, Storage storage) noexcept;
    Shape shape_;
    Generation generation_;
    Storage data_;
};

template <Scalar T>
struct Residual {
    T value;      // rounded diagnostic, not a certificate
    double upper; // upper bound for the exact modulus of b-Ax
};

// One residual per logical entry of b, column-major without padding.
template <Scalar T>
[[nodiscard]] Result<std::vector<Residual<T>>>
original_residual(const PrecisionBuffer<T>& a, const PrecisionBuffer<T>& x,
                  const PrecisionBuffer<T>& b) noexcept;

enum class Verification : std::uint8_t { Verified, Unevaluated, Unsupported };
struct ConsumerId {
    std::uint64_t value;
};
template <Scalar T>
using Verifier =
    std::function<Verification(const PrecisionBuffer<T>&, const PrecisionBuffer<T>&, ConsumerId)>;

template <Scalar T>
class QualifiedProjection {
public:
    // Verify the actual rounded candidate after checking every component
    // against tolerance * scales[row]. The verifier must check all required
    // observations and downstream uses synchronously.
    [[nodiscard]] static Result<QualifiedProjection>
    project_binary64(const PrecisionBuffer<T>& a, const PrecisionBuffer<T>& x,
                     const PrecisionBuffer<T>& b, Generation next, std::span<const double> scales,
                     double tolerance, ConsumerId consumer, const Verifier<T>& verify) noexcept;
    [[nodiscard]] const PrecisionBuffer<T>& candidate() const& noexcept {
        return candidate_;
    }
    [[nodiscard]] const PrecisionBuffer<T>& candidate() const&& = delete;
    [[nodiscard]] ConsumerId consumer() const noexcept {
        return consumer_;
    }

private:
    QualifiedProjection(PrecisionBuffer<T> candidate, ConsumerId consumer) noexcept;
    PrecisionBuffer<T> candidate_;
    ConsumerId consumer_;
};
} // namespace uvlas::numeric
