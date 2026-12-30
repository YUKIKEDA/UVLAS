#include "io/flutter_extraction.hpp"

#include "io/external_detail.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <utility>

namespace uvlas::io {
using numeric::Code;
using numeric::Failure;
FlutterExtraction::FlutterExtraction(CaseHistory::Owner point, FlutterArnoldi&& policy,
                                     std::vector<double>&& diagonal, const ExtractionWork& work)
    : point_(std::move(point)),
      policy_(std::move(policy)),
      diagonal_(std::move(diagonal)),
      work_(work),
      quota_{policy_.forward, 0} {}
namespace {
struct Release {
    std::atomic_flag& busy;
    ~Release() {
        busy.clear();
    }
};
} // namespace
numeric::Result<FlutterExtraction::Owner>
FlutterExtraction::prepare(CaseHistory::Owner point, FlutterAdmission admission,
                           const ExtractionWork& work, const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (!point || !std::isfinite(work.projection_limit) || work.projection_limit < 0 ||
        work.input_gap < 0 || work.physical_gap < 0 || work.output_gap < 0)
        throw Code::InvalidInput;
    const auto key = point->endpoint_key();
    if (work.stamp.model != key.model || work.stamp.trial != key.trial ||
        work.stamp.generation != key.generation)
        throw Code::StaleGeneration;
    using namespace schema_detail;
    const auto root = ExternalAccess::root(point->input().catalog());
    const auto bytes = integer(field(field(root, "resources"), "maximum_memory_bytes"));
    if (bytes <= 0)
        throw Code::ResourceExceeded;
    admission.bytes = std::min(admission.bytes, static_cast<std::uint64_t>(bytes));
    if (point->order() > admission.bytes / sizeof(double))
        throw Code::ResourceExceeded;
    auto diagonal = point->history_diagonal(admission.each, admission.bytes, stop);
    if (!diagonal)
        return std::unexpected(diagonal.error());
    if (diagonal->size() != point->order())
        throw Code::StaleGeneration;
    admission.bytes -= point->order() * sizeof(double);
    auto policy = read_flutter_arnoldi(point->input(), point->order(), admission, stop);
    if (!policy)
        return std::unexpected(policy.error());
    policy->limits.combined_bytes = policy->limits.bytes;
    if (policy->subspace)
        throw Code::Unsupported;
    if (auto check = point->execution(stop); !check)
        return std::unexpected(check.error());
    return Owner(
        new FlutterExtraction(std::move(point), std::move(*policy), std::move(*diagonal), work));
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.extraction.prepare"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.extraction.prepare"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.extraction.prepare"));
}
std::expected<numeric::ArnoldiCandidates, numeric::ArnoldiFailure>
FlutterExtraction::extract(const std::stop_token& stop) noexcept {
    const numeric::ArnoldiDiagnostics empty{policy_.nev, policy_.ncv, {}, {}, {}, 0, 0, 0, 0};
    const auto fail = [&](Code code) {
        return std::unexpected(numeric::ArnoldiFailure{Failure(code, "flutter.extraction"), empty});
    };
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    if (busy_.test_and_set())
        return fail(Code::InvalidInput);
    Release release{busy_};
    if (attempts_ >= policy_.attempts || quota_.used >= quota_.allowed)
        return fail(Code::ResourceExceeded);
    try {
        // Release the retained inverse before reusing the admission for Arnoldi.
        comparison_.reset();
        const coupled::j1::HistoryScaling scales{diagonal_,        policy_.multiplier,
                                                 work_.input_gap,  work_.physical_gap,
                                                 work_.output_gap, work_.workspace};
        auto result = point_->extract(scales, work_.projection_limit, policy_.request(work_.stamp),
                                      policy_.limits, quota_, stop);
        attempts_ += result ? result->diagnostics.attempts : result.error().diagnostics.attempts;
        return result;
    } catch (const std::bad_alloc&) {
        return fail(Code::ResourceExceeded);
    } catch (...) {
        return fail(Code::PrecisionUnresolved);
    }
}
namespace {
class PhysicalHistory final : public numeric::PhysicalAction {
    CaseHistory& point_;
    const ExtractionWork& work_;
    const coupled::j1::HistoryVerification& comparison_;
    mutable std::array<coupled::j1::EndpointLoad, 2> loads_{};
    mutable std::size_t filled_{};

public:
    PhysicalHistory(CaseHistory& point, const ExtractionWork& work,
                    const coupled::j1::HistoryVerification& comparison) noexcept
        : point_(point), work_(work), comparison_(comparison) {}
    EndpointLoads finish() const {
        if (filled_ != 2)
            throw Code::PrecisionUnresolved;
        return {loads_[0], loads_[1]};
    }
    numeric::EigenStamp stamp() const noexcept override {
        return work_.stamp;
    }
    std::size_t order() const noexcept override {
        return point_.order();
    }
    bool supports_two_word(numeric::PairSide side) const noexcept override {
        return side == numeric::PairSide::Right;
    }
    numeric::Result<void> apply(numeric::PairSide side, std::span<const numeric::WordPair> x,
                                std::span<numeric::BoundedWord> y,
                                const std::stop_token& stop) const noexcept override {
        if (!supports_two_word(side))
            return std::unexpected(Failure(Code::PrecisionUnsupported, "flutter.adjoint"));
        auto product = point_.apply(x, work_.physical_gap, stop, &comparison_);
        if (!product)
            return std::unexpected(product.error());
        if (product->values.size() != y.size())
            return std::unexpected(Failure(Code::InvalidInput, "flutter.product"));
        if (auto complete = product->require_complete(); !complete)
            return std::unexpected(complete.error());
        // check_eigenpair applies the restored real column, then the imaginary one.
        if (!product->endpoint_load || filled_ >= loads_.size() ||
            product->endpoint_load->key != point_.endpoint_key())
            return std::unexpected(Failure(Code::StaleGeneration, "flutter.endpoint_load"));
        loads_[filled_++] = *product->endpoint_load;
        for (std::size_t i = 0; i < y.size(); ++i)
            y[i] = {product->values[i], *product->component_error[i]};
        return {};
    }
};
} // namespace
numeric::Result<CheckedMode>
FlutterExtraction::check_right(const numeric::ArnoldiCandidates& batch, std::size_t index,
                               std::uint64_t scope, const std::stop_token& stop,
                               std::optional<numeric::ResidualCheck>* residual) noexcept try {
    if (residual)
        residual->reset();
    if (busy_.test_and_set())
        throw Code::InvalidInput;
    Release release{busy_};
    if (auto clock = point_->execution(stop); !clock)
        return std::unexpected(clock.error());
    const auto convert = [scope](const FlutterTolerance& t) {
        // Round towards zero so the binary budget never exceeds the exact Case budget.
        auto b = t.budget.convert_to<double>();
        if (!std::isfinite(b) || t.budget < 0)
            throw Code::PrecisionUnresolved;
        if (Rational(b) > t.budget)
            b = std::nextafter(b, 0.);
        return numeric::EigenTolerance{b, t.observation, scope};
    };
    const auto& req = policy_.checks;
    numeric::PairAccuracy accuracy{convert(req.residual), convert(req.normalization), {}};
    if (req.backward)
        accuracy.backward = convert(*req.backward);
    if (batch.diagnostics.bytes > policy_.limits.bytes)
        throw Code::ResourceExceeded;
    // Restore the Ritz vector, then keep the physical input and both
    // outputs live during the comparison. PG work has its own trace cap.
    constexpr auto pair_stride = 2 * sizeof(numeric::Multiplier) + sizeof(double) +
                                 sizeof(numeric::WordPair) + 2 * sizeof(numeric::BoundedWord);
    const auto remaining = policy_.limits.bytes - batch.diagnostics.bytes;
    if (diagonal_.size() > remaining / pair_stride)
        throw Code::ResourceExceeded;
    const auto pair_bytes = diagonal_.size() * pair_stride;
    const numeric::PairLimits limits{policy_.limits.order, pair_bytes, work_.workspace.integer_bits,
                                     residual};
    if (!comparison_)
        comparison_.emplace(work_.stamp, point_->model(), point_->endpoint());
    const coupled::j1::HistoryVerification verification{
        *comparison_,
        work_.stamp,
        {policy_.limits.order, remaining - pair_bytes, 100000000, work_.workspace.integer_bits}};
    const PhysicalHistory op(*point_, work_, verification);
    auto result = numeric::check_right_ritz(op, batch, index, diagonal_, policy_.multiplier,
                                            accuracy, limits, quota_, stop);
    auto rated = numeric::with_rates(std::move(result), point_->model().plate.step, stop);
    if (auto clock = point_->execution(stop); !clock)
        return std::unexpected(clock.error());
    if (!rated)
        return std::unexpected(rated.error());
    return CheckedMode{std::move(rated->pair), std::move(rated->rates), op.finish()};
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.check_right"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.check_right"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.check_right"));
}
} // namespace uvlas::io
