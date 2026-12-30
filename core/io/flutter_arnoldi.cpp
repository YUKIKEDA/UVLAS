#include "io/flutter_arnoldi.hpp"

#include "io/external_detail.hpp"
#include "io/transport_policy.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <stdexcept>

namespace uvlas::io {
namespace {
using namespace external_detail;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> item) {
    if (!item)
        throw item.error();
    return std::move(*item);
}
U count(NodeView parent, Text key) {
    const auto n = field(parent, key);
    const auto v = n.value();
    if (const auto* p = std::get_if<U>(&v))
        return *p;
    return static_cast<U>(take(read_index(n)));
}
struct Reader {
    const PlateFields& fields;
    FlutterAdmission cap;
    const std::stop_token& stop;
    void tick() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(cap.actions > 0);
        --cap.actions;
    }
    void reserve(U n, U size) {
        admit(n <= cap.bytes / size);
        cap.bytes -= n * size;
    }
    const ConvertedQuantity& get(NodeView parent, Text name) {
        tick();
        const auto id = field(parent, name).ordinal();
        const auto& values = fields.quantities;
        const auto it =
            std::lower_bound(values.begin(), values.end(), id, [&](const auto& q, auto ordinal) {
                tick();
                return q.field < ordinal;
            });
        if (it == values.end() || it->field != id)
            throw Code::StaleGeneration;
        return *it;
    }
    Rational exact(NodeView parent, Text name) {
        reserve(2, cap.each.bits / 8 + 1);
        auto q = take(get(parent, name).original.materialize(cap.each));
        check(q >= 0);
        return q;
    }
    double project(NodeView parent, Text name, bool tolerance = false) {
        const auto& q = get(parent, name);
        auto value = [&](const SiRecipe& x) { return take(x.materialize(cap.each)); };
        const auto x = value(q.original);
        if (tolerance)
            check(x > 0);
        const auto d = tolerance ? transport_detail::lower(x) : x.convert_to<double>();
        if (!std::isfinite(d) || (x != 0 && d == 0))
            throw Code::PrecisionUnresolved;
        const auto dimension = q.original.dimension();
        auto ok = check_si_error(dimension, x, x, abs(x - Rational(d)),
                                 {dimension, value(q.scale), value(q.absolute), value(q.relative)},
                                 cap.each.bits);
        if (!ok)
            throw ok.error();
        return d;
    }
    double real(NodeView entry) {
        supported(take(get(entry, "imaginary").original.materialize(cap.each)) == 0);
        return project(entry, "real");
    }
    std::vector<double> seed(NodeView input, std::size_t n) {
        reserve(n, sizeof(double));
        std::vector<double> values;
        if (tag(input) == "uniform_nonzero") {
            const auto d = real(field(input, "value"));
            check(d != 0);
            admit(n <= cap.actions);
            values.reserve(n);
            for (std::size_t i = 0; i < n; ++i) {
                tick();
                values.push_back(d);
            }
        } else {
            check(tag(input) == "explicit_layout");
            if (!cap.layout || parse_digest(text(field(input, "layout"))) != *cap.layout)
                throw Failure(Code::StaleGeneration, "flutter.seed_layout");
            const auto list = field(input, "values");
            check(list.size() == n);
            values.reserve(n);
            bool nonzero = false;
            for (auto item = list.first(); item; item = item->next()) {
                const auto d = real(*item);
                nonzero |= d != 0;
                values.push_back(d);
            }
            check(nonzero);
        }
        return values;
    }
    FlutterRequirements requirements(NodeView node, std::size_t order) {
        const auto tolerance = [&](Text key, Text observation) {
            return FlutterTolerance{exact(node, key), identifier(node, observation)};
        };
        FlutterRequirements r{tolerance("residual", "residual_observation"),
                              tolerance("normalization", "normalization_observation"),
                              tolerance("orthogonality", "orthogonality_observation"),
                              {},
                              exact(node, "association_absolute"),
                              exact(node, "association_relative"),
                              std::get<bool>(field(node, "left").value()),
                              std::get<bool>(field(node, "physical_coverage").value()),
                              {}};
        check(r.physical_coverage);
        const auto backward = field(node, "backward");
        if (tag(backward) == "required")
            r.backward.emplace(
                FlutterTolerance{exact(backward, "budget"), identifier(backward, "observation")});
        const auto clusters = field(node, "clusters");
        reserve(clusters.size(), sizeof(std::vector<U>));
        r.clusters.reserve(clusters.size());
        for (auto entry = clusters.first(); entry; entry = entry->next()) {
            tick();
            const auto list = field(*entry, "members");
            check(list.size() > 0 && list.size() <= order &&
                  list.size() == count(*entry, "expected_dimension"));
            reserve(list.size(), sizeof(U));
            auto& members = r.clusters.emplace_back();
            members.reserve(list.size());
            for (auto member = list.first(); member; member = member->next()) {
                tick();
                const auto index = static_cast<U>(take(read_index(*member)));
                check(index < order);
                for (auto previous : members) {
                    tick();
                    check(previous != index);
                }
                members.push_back(index);
            }
        }
        return r;
    }
    FlutterArnoldi read(NodeView root, std::size_t n) {
        tick();
        check(fields.window.has_value());
        const auto eigen = field(field(root, "numerics"), "eigen");
        supported(tag(eigen) == "arnoldi" && tag(eigen, "target") == "step_map" &&
                  tag(field(eigen, "selector")) == "largest_magnitude");
        const auto requested = count(eigen, "nev"), subspace = count(eigen, "ncv");
        check(n >= 3 && requested > 0 && requested <= n - 2 && subspace >= requested + 2 &&
              subspace <= n);
        const auto limits = field(eigen, "limits"), memory = field(limits, "backend_memory");
        supported(tag(memory, "admission") == "estimate");
        const auto attempts = count(limits, "maximum_attempts"),
                   forward = count(limits, "maximum_forward");
        numeric::ArnoldiLimits algorithm{count(limits, "maximum_order"),
                                         count(limits, "maximum_results"),
                                         count(limits, "maximum_ncv"),
                                         count(limits, "maximum_backend_iterations"),
                                         0,
                                         count(memory, "maximum_bytes")};
        admit(n <= algorithm.order && requested + 1 <= algorithm.candidates &&
              subspace <= algorithm.ncv && algorithm.iterations > 0 && attempts > 0 &&
              forward > 0 && algorithm.backend_estimate_bytes > 0);
        const auto multiplier = project(eigen, "eigenvalue_scale");
        check(multiplier > 0);
        const auto tolerance = project(eigen, "backend_tolerance", true);
        auto checks = requirements(field(eigen, "requirements"), n);
        auto initial = seed(field(eigen, "seed"), n);
        algorithm.bytes = cap.bytes;
        tick();
        return {fields.source,
                fields.requirements,
                multiplier,
                tolerance,
                static_cast<std::size_t>(requested),
                static_cast<std::size_t>(subspace),
                std::move(initial),
                algorithm,
                attempts,
                forward,
                count(limits, "maximum_adjoint"),
                count(limits, "maximum_inverse"),
                tag(eigen, "packet") == "subspace",
                std::move(checks)};
    }
};
} // namespace
numeric::Result<FlutterArnoldi> read_flutter_arnoldi(const StaticInput& point, std::size_t order,
                                                     FlutterAdmission limits,
                                                     const std::stop_token& stop) noexcept try {
    Reader reader{point.plate().input().data(), limits, stop};
    return reader.read(schema_detail::ExternalAccess::root(point.catalog()), order);
} catch (const Failure& e) {
    return std::unexpected(e);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.arnoldi"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.arnoldi"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.arnoldi"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.arnoldi"));
}
} // namespace uvlas::io
