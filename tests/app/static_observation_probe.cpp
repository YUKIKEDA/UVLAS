#include "compare_static_observation.hpp"
#include "flat_replay_profile.hpp"
#include "recover_flat_rhs.hpp"
#include "si_host_limits.hpp"
#include "structure/exact_polynomial_detail.hpp"

#include <array>
#include <iostream>
#include <optional>
#include <utility>

// V-USE, IO4-01, IO4-02: compare the accepted state, independently of CSV export and of Python's
// oracle. This fixture has one observation, three displacements and a unit reference length.
int main() {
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
    std::array<std::optional<structure::ExactRational>, 3> allowed;
    for (auto& tolerance : allowed) {
        // A5-01: the absolute zero-displacement limit is 1e-10 times L.
        auto exact =
            structure::ExactRational::from_integer_pair("1", "10000000000", work.algebra, plan);
        if (!exact)
            return 4;
        tolerance.emplace(std::move(*exact));
    }
    const auto& accepted = solved->accepted;
    const auto compared = app::compare_static_observation(
        run->validated, accepted, accepted.identity(), core::ObservationId{1}, allowed, work, plan);
    if (!compared)
        return 5;
    using structure::detail::ExactFactory;
    for (std::size_t i = 0; i < compared->size(); ++i) {
        const auto& row = (*compared)[i];
        if (row.has_value() != (i < allowed.size()))
            return 6;
        if (row)
            std::cout << i << ' ' << ExactFactory::value(row->error_upper).str() << ' '
                      << ExactFactory::value(row->case_tolerance).str() << ' '
                      << row->within_case_tolerance << ' ' << row->within_fixed_tolerance << '\n';
    }
    return std::cout ? 0 : 7;
}
