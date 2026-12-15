#include "compare_static_observation.hpp"
#include "flat_replay_profile.hpp"
#include "recover_flat_rhs.hpp"
#include "si_host_limits.hpp"
#include "structure/exact_polynomial_detail.hpp"

#include <array>
#include <iostream>
#include <optional>
#include <string_view>
#include <utility>

// V-USE, IO4-01, IO4-02: compare the accepted state, independently of CSV export and of Python's
// oracle. Both unloaded plates have unit reference length. The original
// fixture checks all three components; the split fixture checks five of nine.
int main(int argc, char** argv) {
    const bool split = argc == 2 && std::string_view{argv[1]} == "--split";
    if (!split && argc != 1)
        return 8;
    using namespace uvlas;
    auto input = app::validate_case_file("case.json", {});
    if (!input)
        return 1;
    const auto caps = app::si_host_limits();
    const structure::PgReferenceLimits wall{
        caps.exact(), app::si_host_bytes, app::si_host_bytes, {}};
    auto run = app::prepare_validated_static_case(std::move(*input), "requests.json", {}, wall);
    if (!run)
        return 2;
    coupling::detail::CasePgFlatReplay replay;
    const auto solved = app::run_flat_equilibrium(run->view(), replay, {});
    if (!solved)
        return 3;
    auto& plan = *run->memory;
    const auto work = app::flat_replay_trial_limits(plan, {}).arithmetic;
    const auto& accepted = solved->accepted;
    const auto& validated = run->validated;
    struct Selection {
        std::uint64_t id;
        std::array<bool, 3> enabled;
    };
    constexpr std::array multiple{Selection{2, {true, true, false}},
                                  Selection{31, {true, false, true}},
                                  Selection{17, {false, true, false}}};
    constexpr std::array single{Selection{1, {true, true, true}}};
    const std::span<const Selection> selected =
        split ? std::span<const Selection>{multiple} : std::span<const Selection>{single};
    if (validated.observations.populated != (split ? 2U : 1U) ||
        accepted.observations().size() != selected.size())
        return 9;
    for (const auto& entry : selected) {
        const auto id = core::ObservationId{entry.id};
        std::array<std::optional<structure::ExactRational>, 3> allowed;
        for (std::size_t i = 0; i < allowed.size(); ++i) {
            if (!entry.enabled[i])
                continue;
            // A5-01: the absolute zero-displacement limit is 1e-10 times L.
            auto exact =
                structure::ExactRational::from_integer_pair("1", "10000000000", work.algebra, plan);
            if (!exact)
                return 4;
            allowed[i].emplace(std::move(*exact));
        }
        const auto compare = [&] {
            return app::compare_static_observation(validated, accepted, accepted.identity(), id,
                                                   allowed, work, plan);
        };
        if (split) {
            // Require a bijection between the fixed allowances and the
            // selected columns, and leave the accepted sample unchanged.
            const std::size_t other = entry.enabled[0] == entry.enabled[1] ? 2 : 1;
            std::swap(allowed[0], allowed[other]);
            const auto wrong = compare();
            std::swap(allowed[0], allowed[other]);
            if (wrong || wrong.error().code != core::FailureCode::InvalidInput)
                return 10;
        }
        const auto compared = compare();
        if (!compared)
            return 5;
        using structure::detail::ExactFactory;
        for (std::size_t i = 0; i < compared->size(); ++i) {
            const auto& row = (*compared)[i];
            if (row.has_value() != (i < allowed.size() && entry.enabled[i]))
                return 6;
            if (!row)
                continue;
            if (split)
                std::cout << entry.id << ' ';
            std::cout << i << ' ' << ExactFactory::value(row->error_upper).str() << ' '
                      << ExactFactory::value(row->case_tolerance).str() << ' '
                      << row->within_case_tolerance << ' ' << row->within_fixed_tolerance << '\n';
        }
    }
    return std::cout ? 0 : 7;
}
