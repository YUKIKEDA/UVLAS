#include "app/static_output.hpp"

#include "app/build_info.hpp"
#include "app/flutter.hpp"
#include "io/checkpoint_native.hpp"
#include "io/external_detail.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

namespace uvlas::app {
namespace {
using namespace io;
using numeric::Code;
using numeric::Failure;
namespace native = checkpoint_native;
namespace ref = reference_detail;
using Access = schema_detail::ExternalAccess;
std::string hex(const SourceDigest& digest) {
    constexpr std::string_view digits = "0123456789abcdef";
    std::string result;
    for (auto x : digest) {
        result += digits[x >> 4];
        result += digits[x & 15];
    }
    return result;
}
void append(std::ostringstream& out, const StaticObservations& result, std::uint64_t accepted) {
    constexpr std::array names{"position", "displacement", "reaction",
                               "force",    "moment",       "force_coefficient"};
    constexpr std::array sides{"left", "right", "both"};
    constexpr std::array depths{"none", "interior", "lower", "upper"};
    using Kind = StaticQuantity;
    for (const auto& row : result.rows) {
        for (std::size_t i = 0;
             i < (row.status == ValueStatus::ZeroDynamicPressure ? 3 : row.components.size());
             ++i) {
            const auto q = row.quantity;
            const char* unit = q == Kind::Position || q == Kind::Displacement ? "m"
                               : q == Kind::ForceCoefficient                  ? "1"
                               : q == Kind::Moment || i >= 3                  ? "N m"
                                                                              : "N";
            out << row.id << ',' << row.owner << ',' << names.at(static_cast<unsigned>(q))
                << ",world,"
                << "xyz"[i % 3] << ',' << unit << ',' << row.time << "," << accepted << ",0,"
                << sides.at(static_cast<unsigned>(row.side)) << ','
                << depths.at(static_cast<unsigned>(row.depth_side));
            for (const auto& x : row.location)
                out << ',' << x;
            if (row.status == ValueStatus::ZeroDynamicPressure)
                out << ",zero_dynamic_pressure,,\n";
            else
                out << ",computed," << row.components.at(i).center << ','
                    << row.components.at(i).radius << '\n';
        }
    }
}
std::string csv(const StaticObservations& result, std::span<const TimedSample> subsequent = {},
                std::uint64_t first = 0) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "id,owner,quantity,basis,axis,unit,time_s,accepted,segment,side,depth_side,location_1,"
           "location_2,location_3,status,center,radius\n";
    append(out, result, first);
    for (const auto& sample : subsequent)
        append(out, sample.values, sample.accepted);
    if (!out)
        throw Code::ResourceExceeded;
    return std::move(out).str();
}
std::string trial_json(const std::optional<FlutterTrial>& t) {
    if (!t)
        return "null";
    return "{\"branch\":" + std::to_string(t->branch) +
           ",\"attempt\":" + std::to_string(t->attempt) +
           ",\"parent\":" + std::to_string(t->parent) + ",\"speed_m_s\":\"" + t->speed.str() +
           "\"}";
}
std::string_view continuation_name(FlutterState state) {
    using enum FlutterState;
    switch (state) {
    case Pending:
        return "pending";
    case ReachedUpper:
        return "reached_upper";
    case NoIncrement:
        return "no_increment";
    case PointLimit:
        return "point_limit";
    case RetryLimit:
        return "retry_limit";
    case NeedsArclength:
        return "needs_arclength";
    case LimitPoint:
        return "limit_point";
    case AmbiguousBranch:
        return "ambiguous_branch";
    case Rejected:
        return "rejected";
    }
    throw Code::InvalidInput;
}
std::string_view multiplier_name(numeric::RootKind kind) {
    using enum numeric::RootKind;
    switch (kind) {
    case Zero:
        return "zero";
    case PositiveReal:
        return "positive_real";
    case NegativeReal:
        return "negative_real";
    case Oscillatory:
        return "oscillatory";
    }
    throw Code::InvalidInput;
}
std::string_view angle_name(numeric::AngleDecision angle) {
    using enum numeric::AngleDecision;
    switch (angle) {
    case Within:
        return "within";
    case Exceeds:
        return "exceeds";
    case Unresolved:
        return "unresolved";
    case RankDeficient:
        return "rank_deficient";
    }
    throw Code::InvalidInput;
}
void bounds(std::ostream& out, const numeric::RateInterval& interval) {
    out << "[\"" << interval.lower.str() << "\",\"" << interval.upper.str() << "\"]";
}
void indices(std::ostream& out, std::span<const std::size_t> ids) {
    out << '[';
    for (std::size_t i = 0; i < ids.size(); ++i)
        out << (i ? "," : "") << ids[i];
    out << ']';
}
void load_channel(std::ostream& out, const coupled::j1::EndpointLoad& load, std::size_t start) {
    out << '[';
    for (std::size_t i = start; i < start + 3; ++i) {
        const auto& local = load.local.at(i);
        // Only the local center and radius share the binary exponent.
        out << (i == start ? "" : ",") << R"({"center":[)" << local.center.hi << ','
            << local.center.lo << R"(],"local_radius":)" << local.radius << R"(,"exponent":)"
            << local.exponent << R"(,"mapping_radius_si":)" << load.mapping.at(i)
            << R"(,"solve_radius_si":)" << load.solve.at(i) << '}';
    }
    out << ']';
}
void mode_diagnostics(std::ostream& out, const CheckedMode& root) {
    const auto& pair = root.pair;
    const auto& limits = pair.requested;
    auto bound = [&](double upper, const numeric::EigenTolerance& limit) {
        out << R"({"upper":)" << upper << R"(,"budget":)" << limit.budget << R"(,"observation":")"
            << limit.observation << R"("})";
    };
    out << R"(,"right_pair":{"order":)" << pair.vector.size() << R"(,"residual":)";
    bound(pair.residual_upper, limits.residual);
    out << R"(,"normalization":)";
    bound(pair.normalization_upper, limits.normalization);
    out << R"(,"backward":)";
    if (pair.backward_upper)
        bound(*pair.backward_upper, limits.backward.value());
    else
        out << "null";
    const auto& loads = root.endpoint_loads;
    out << R"(},"next_endpoint":{"basis":"world","moment_origin_m":[)";
    for (std::size_t i = 0; i < loads.real.origin.size(); ++i) {
        const auto& x = loads.real.origin[i];
        out << (i ? "," : "") << '[' << x.hi << ',' << x.lo << ']';
    }
    const auto direction = [&](const auto& load) {
        out << R"({"force_N":)";
        load_channel(out, load, 0);
        out << R"(,"moment_N_m":)";
        load_channel(out, load, 3);
        out << '}';
    };
    out << R"(],"real":)";
    direction(loads.real);
    out << R"(,"imag":)";
    direction(loads.imag);
    out << '}';
}
void conjugates_json(std::ostream& out, const ConjugateInventory& inventory) {
    out << R"({"real":)";
    indices(out, inventory.real);
    out << R"(,"nonreal":[)";
    bool first = true;
    for (const auto& group : inventory.nonreal) {
        out << (first ? "" : ",") << R"({"positive":)";
        first = false;
        indices(out, group.positive);
        out << R"(,"negative":)";
        indices(out, group.negative);
        out << R"(,"direction":")"
            << (group.direction == DirectionEvidence::ExactConjugate ? "exact_conjugate"
                                                                     : "unresolved")
            << R"("})";
    }
    out << "]}";
}
void spectra_json(std::ostream& out, const FlutterStatus& status) {
    if (!status.accepted || !status.spectra)
        return;
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << R"(,"coverage":"unresolved","accepted_spectra":[)";
    bool first = true;
    bool finite_growth = false;
    bool linked = false;
    for (const auto& p : status.spectra->points()) {
        linked |= p.trial.parent != 0;
        out << (first ? "" : ",") << R"({"trial":)" << trial_json(p.trial) << R"(,"step_s":")"
            << p.trial.step.str() << R"(","roots":[)";
        first = false;
        for (std::size_t i = 0; i < p.roots.size(); ++i) {
            const auto& root = p.roots[i];
            const auto& z = root.pair.eigenvalue;
            out << (i ? "," : "") << R"({"real":[)" << z.real.hi << ',' << z.real.lo
                << R"(],"imag":[)" << z.imag.hi << ',' << z.imag.lo << R"(],"multiplier_kind":")"
                << multiplier_name(root.rates.kind) << R"(","at_static_boundary":)"
                << (root.rates.at_static_boundary ? "true" : "false")
                << R"(,"growth_sign":"unresolved","principal":)";
            if (const auto& rates = root.rates.principal) {
                finite_growth = true;
                out << R"({"growth_per_s":)";
                bounds(out, rates->growth);
                out << R"(,"angular_frequency_rad_s":)";
                bounds(out, rates->angular_frequency);
                out << '}';
            } else {
                out << "null";
            }
            mode_diagnostics(out, root);
            out << '}';
        }
        out << R"(],"conjugates":)";
        conjugates_json(out, p.conjugates);
        out << R"(,"displacement_groups":[)";
        for (std::size_t i = 0; i < p.from_parent.size(); ++i) {
            const auto& group = p.from_parent[i];
            out << (i ? "," : "") << R"({"parent":)";
            indices(out, group.reference);
            out << R"(,"current":)";
            indices(out, group.observed);
            out << R"(,"angle":")" << angle_name(p.angles.at(i)) << R"("})";
        }
        out << "]}";
        if (p.trial == *status.accepted) {
            // Only this prefix was accepted. Neither MAC groups nor the
            // arithmetic widths in principal rates are physical evidence.
            out << R"(],"coverage_gaps":["spectral_range","physical_eligibility")";
            if (finite_growth)
                out << R"(,"growth_uncertainty")";
            if (linked)
                out << R"(,"mode_correspondence")";
            if (std::ranges::any_of(status.unresolved, [](const auto& range) {
                    return range.state != FlutterState::ReachedUpper;
                }))
                out << R"(,"continuation")";
            out << ']';
            return;
        }
    }
    throw Code::StaleGeneration;
}
void flutter_json(std::ostream& out, const FlutterStatus& status) {
    out << ",\"accepted_trial\":" << trial_json(status.accepted)
        << ",\"pending_trial\":" << trial_json(status.pending);
    if (!status.unresolved.empty()) {
        out << R"(,"unresolved_ranges":[)";
        bool first = true;
        for (const auto& range : status.unresolved) {
            out << (first ? "" : ",") << R"({"branch":)" << range.branch << R"(,"lower_m_s":")"
                << range.interval.lower.str() << R"(","upper_m_s":")" << range.interval.upper.str()
                << R"(","continuation":")" << continuation_name(range.state)
                << R"(","last_accepted_m_s":)";
            if (range.accepted)
                out << '"' << range.accepted->str() << '"';
            else
                out << "null";
            out << '}';
            first = false;
        }
        out << ']';
    }
    spectra_json(out, status);
    if (status.extraction_failure) {
        const auto& failure = *status.extraction_failure;
        const auto& d = failure.diagnostics;
        const auto counter = [&](const auto& value) {
            if (value)
                out << *value;
            else
                out << "null";
        };
        out << R"(,"failed_extraction":{"nev":)" << d.requested << R"(,"ncv":)" << d.subspace
            << R"(,"attempts":)" << d.attempts << R"(,"forward_limit":)" << failure.forward_limit
            << R"(,"forward_calls":)" << d.actions << R"(,"iteration_limit":)"
            << failure.iteration_limit << R"(,"backend_iterations":)";
        counter(d.backend_iterations);
        out << R"(,"backend_actions":)";
        counter(d.backend_actions);
        out << R"(,"converged":)";
        counter(d.converged);
        out << '}';
    }
    if (status.residual) {
        const auto& r = status.residual->bound;
        out << std::setprecision(std::numeric_limits<double>::max_digits10)
            << ",\"residual\":{\"candidate\":" << status.residual->candidate << ",\"row\":" << r.row
            << ",\"center\":" << r.center << ",\"radius\":" << r.radius
            << ",\"upper\":" << r.envelope << ",\"budget\":" << r.budget << "}";
    }
    if (!out)
        throw Code::ResourceExceeded;
}
} // namespace
numeric::Result<std::string> static_destination(const ReferenceInput& source,
                                                bool transient) noexcept try {
    using namespace schema_detail;
    auto output = field(Access::root(source.catalog()), "output");
    auto name = text(field(output, "directory"));
    if (tag(output, "overwrite") != "reject_existing" ||
        (!transient && tag(field(output, "checkpoint")) != "off") ||
        std::get<bool>(field(field(output, "visualization"), "enabled").value()))
        throw Code::Unsupported;
    if (name.empty() || name.size() > 64 || name.front() == '.' || name.back() == '.' ||
        !std::ranges::all_of(name, [](char c) {
            return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-' || c == '_' ||
                   c == '.';
        }))
        throw Code::Unsupported;
    return std::string(name);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "run.output_alloc"));
} catch (Code c) {
    return std::unexpected(Failure(c, "run.output_policy"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "run.output_policy"));
}
numeric::Result<std::string> publish_static(const ReferenceInput& source,
                                            const std::string& destination, const Rational* step,
                                            unsigned intervals, const StaticNumerics* policy,
                                            const numeric::Result<Publication>& run,
                                            const std::stop_token& stop,
                                            const FlutterStatus* flutter) noexcept try {
    const auto& root = ref::RestartAccess::root(source);
    const auto info = build_info();
    if (!info)
        return std::unexpected(info.error());
    const auto& doc = Access::document(source.catalog());
    const auto raw = doc.snapshot();
    std::string provenance = "{\"case_sha256\":\"" + hex(doc.identity()->digest) + "\"";
    if (step)
        provenance += ",\"wake_age_step_seconds\":\"" + step->str() +
                      "\",\"wake_age_intervals\":" + std::to_string(intervals);
    provenance += ",\"build\":" + info->json;
    if (flutter && flutter->requirements)
        provenance += ",\"si_sha256\":\"" + hex(*flutter->requirements) + "\"";
    else if (policy)
        provenance += ",\"si_sha256\":\"" + hex(policy->requirements.digest) + "\"";
    provenance += "}\n";
    std::string status;
    if (run) {
        status = "{\"ok\":true,\"reason\":\"converged\",\"iterations\":" +
                 std::to_string(run->execution.spent.iterations) +
                 ",\"observations\":" + std::to_string(run->observations.rows.size()) +
                 ",\"file\":\"observations.csv\"";
        if (run->first_accepted || !run->subsequent.empty())
            status += ",\"last_accepted\":" +
                      std::to_string(run->subsequent.empty() ? run->first_accepted
                                                             : run->subsequent.back().accepted) +
                      ",\"samples\":" + std::to_string(1 + run->subsequent.size());
        if (run->comparison)
            status += ",\"comparison_input\":\"comparison-input.csv\"";
        status += "}\n";
    } else {
        const auto last = flutter ? (flutter->accepted ? std::to_string(flutter->accepted->attempt)
                                                       : std::string("null"))
                          : run.error().accepted ? std::to_string(run.error().accepted->value)
                                                 : std::string("null");
        status = "{\"ok\":false,\"last_accepted\":" + last +
                 ",\"code\":" + std::to_string(static_cast<unsigned>(run.error().code)) +
                 ",\"operation\":\"" + run.error().operation.data() + "\"";
    }
    std::string data =
        run ? csv(run->observations, run->subsequent, run->first_accepted) : std::string{};
    const std::array<std::string, 5> names{"resolved-case.json", "provenance.json", "status.json",
                                           "observations.csv", "comparison-input.csv"};
    static std::atomic<std::uint64_t> count{};
    const auto temp = ".uvlas-stage-" +
                      std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) +
                      "-" + std::to_string(count.fetch_add(1));
    auto stage = native::directory(root, temp, true);
    std::size_t started = 0;
    try {
        auto write = [&](auto bytes) {
            native::write_file(stage, names.at(started++), bytes, stop);
        };
        write(raw);
        write(std::as_bytes(std::span(provenance)));
        if (run)
            write(std::as_bytes(std::span(status)));
        else
            native::write_text(stage, names.at(started++), stop, [&](std::ostream& out) {
                out << status;
                if (flutter)
                    flutter_json(out, *flutter);
                out << "}\n";
            });
        if (run)
            write(std::as_bytes(std::span(data)));
        if (run && run->comparison) {
            const auto comparison = csv(*run->comparison);
            write(std::as_bytes(std::span(comparison)));
        }
        ref::active(stop);
        native::publish(root, stage, temp, destination);
    } catch (...) {
        native::discard(root, stage, temp, std::span(names).first(started));
        throw;
    }
    if (!run)
        return std::unexpected(run.error());
    return data;
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "run.output_alloc"));
} catch (Code code) {
    return std::unexpected(Failure(code, "run.output"));
} catch (const ref::Stop& e) {
    return std::unexpected(Failure(e.code, "run.output"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "run.output"));
}
} // namespace uvlas::app
