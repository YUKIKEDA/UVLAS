#include "case_wing_geometry_test.cpp"

#include <cstdlib>

TEST_CASE("Formal mirrored Case geometry and admission", "[.formal-mirrored-admission]") {
    const auto* path = std::getenv("UVLAS_FORMAL_MIRRORED_CASE");
    REQUIRE(path != nullptr);
    const auto* size = std::getenv("UVLAS_FORMAL_MIRRORED_CHORD");
    REQUIRE(size != nullptr);
    const auto m = std::stoull(size), n = m == 2 ? 8 : 2 * m;
    std::ifstream input{path, std::ios::binary};
    REQUIRE(input);
    const std::string bytes{std::istreambuf_iterator<char>(input), {}};
    const auto source = read(bytes);
    Run run;
    auto caps = limits();
    caps.geometry.counts = {18000, 52000, 17000, 260, 34000, 17000};
    caps.geometry.max_steps = 8'000'000'000ULL;
    c::CaseWingDiagnostic diagnostic;
    const auto t0 = std::chrono::steady_clock::now();
    auto geometry = c::CaseWingGeometry::prepare(
        source, run.context, {}, projection(core::Precision::Binary64), caps, *run.geometry,
        *run.global, run.motion, run.memory, &diagnostic, c::CaseWingStraightWake{});
    const auto elapsed = [&] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };
    std::cout << "prepared=" << geometry.has_value()
              << " diagnostic=" << static_cast<int>(diagnostic.phase)
              << " bytes=" << run.memory.allocated_bytes() << " seconds=" << elapsed() << std::endl;
    const auto prepared = take(std::move(geometry));
    const auto count = prepared.cells().size();
    REQUIRE(count == 2 * m * n);
    REQUIRE(prepared.wake_bands().size() == 2 * n);
    const auto& contact = take(prepared.global()).get();
    const auto plan = contact.work_plan();
    REQUIRE(plan);
    std::cout << "global_contact_candidates=" << plan->candidates
              << " global_contact_payload_bytes=" << plan->payload_bytes
              << " global_reserved_steps=" << plan->reserved_steps
              << " global_executed_steps=" << plan->executed_steps << std::endl;
    std::vector<std::size_t> row(count);
    std::array<std::vector<c::HarmonicCirculationRhs>, 4> drive;
    constexpr double omega = 8. / 1.114285714285714;
    for (std::size_t i = 0; i < count; ++i) {
        const auto& cell = prepared.cells()[i];
        row[reference_index(cell, m, n)] = i;
        const auto wing = static_cast<std::size_t>((cell.surface - 1) / 2);
        const auto nz = word(cell.normal[2]);
        const auto x = word(cell.position[0]);
        for (std::size_t d = 0; d < drive.size(); ++d) {
            const auto axis = wing == 0 ? .375 : 5.25;
            const auto rhs = d / 2 != wing
                                 ? Complex{}
                                 : (d % 2 == 0 ? Complex{0., omega * nz}
                                               : Complex{-20 * nz, -omega * (x - axis) * nz});
            drive[d].push_back({cell.face, a::SingleWord{static_cast<double>(rhs.real())},
                                a::SingleWord{static_cast<double>(rhs.imag())}});
        }
    }
    std::vector<c::HarmonicReflectionPair> pairs;
    for (std::size_t i = 0; i < count; ++i)
        if (const auto j = i % n; j < n / 2)
            pairs.push_back(
                {prepared.cells()[row[i]].face, prepared.cells()[row[i / n * n + n - 1 - j]].face});
    const std::vector<double> scales(count, 20.);
    const std::vector<ls::UnitDimensions> gamma_units(count, {2, 0, -1, 0, 0, 0});
    const std::vector<ls::UnitDimensions> velocity_units(count, {1, 0, -1, 0, 0, 0});
    c::DiscreteCirculationRequest solving{
        {scales, scales, gamma_units, velocity_units, harmonic_context(run.context)},
        {static_cast<core::Index>(count / 2 - 1), 1, static_cast<core::Index>(n), 5, metadata},
        {ls::Norm::L2, 1e-12, 0., 1e-12, core::ObservationId{20}, core::ObservationId{21}},
        core::RhsGeneration{3},
        core::NumericalGeneration{4},
        6e-9,
        1e-13,
        1e-12,
        0.};
    solving.certified_closed_contour = true;
    solving.contour_workers = 2;
    const c::DiscreteNonpenetrationLimits action{
        {core::Precision::TwoWord, 1e-12},
        {core::Precision::TwoWord, 1e-12, 1e-12},
        {caps.geometry,
         {numerics::linear::EstimateAdmission{65536}, 1000000000},
         150'000'000'000ULL},
        150'000'000'000ULL,
        70'000'000'000'000ULL};
    std::array<std::span<const c::HarmonicCirculationRhs>, 1> drives;
    const std::array ages{0.0};
    const c::CaseWingHarmonicRequest request{
        {{c::CaseWingHarmonicGroup{1, 2}, {3, 4}}}, drives, omega, ages, 16, pairs};
    const auto budget = projection(core::Precision::TwoWord);
    const c::CaseWingHarmonicProjection loading{
        budget.representation, budget.exact, budget.position[0], budget.velocity, budget.position};
    const auto solve = [&] {
        return c::solve_case_wing_harmonic(source, prepared, run.context, request, loading,
                                           caps.chart, action, solving, run.memory);
    };
    for (std::size_t d = 0; d < drive.size(); ++d) {
        drives[0] = drive[d];
        const auto before = run.memory.allocated_bytes();
        const auto result = solve();
        REQUIRE_FALSE(result);
        std::cout << "drive=" << d << " code=" << static_cast<int>(result.error().code)
                  << " rows=" << count << " pairs=" << pairs.size()
                  << " allocated_bytes=" << (run.memory.allocated_bytes() - before)
                  << " seconds=" << elapsed() << std::endl;
        CHECK(result.error().code == ResourceExceeded);
    }
    std::swap(pairs[0][1], pairs[1][1]);
    const auto wrong = solve();
    REQUIRE_FALSE(wrong);
    CHECK(wrong.error().code == InvalidInput);
}
