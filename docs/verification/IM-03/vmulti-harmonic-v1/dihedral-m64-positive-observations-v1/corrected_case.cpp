#include <iomanip>
#include "case_wing_geometry_test.cpp"

#include <cstdlib>

TEST_CASE("Formal positive product four-drive solve", "[.formal-mirrored-admission]") {
    const auto* path = std::getenv("UVLAS_FORMAL_MIRRORED_CASE");
    REQUIRE(path != nullptr);
    const auto* size = std::getenv("UVLAS_FORMAL_MIRRORED_CHORD");
    REQUIRE(size != nullptr);
    const auto m = std::stoull(size), n = m == 2 ? 8 : 2 * m;
    std::ifstream input{path, std::ios::binary};
    REQUIRE(input);
    const std::string bytes{std::istreambuf_iterator<char>(input), {}};
    const auto source = read(bytes);
    struct LimitedRun {
        core::ResourcePlan memory{UINT64_C(10) << 30U};
        std::unique_ptr<a::GeometryWorkspace> geometry = test_geometry::workspace(memory);
        std::unique_ptr<a::GlobalWorkspace> global = take(a::GlobalWorkspace::create(memory, metadata));
        p::CurveWorkspace motion;
        a::GeometryContext context = test_geometry::context();
    } run;
    run.context.time = 0;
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
    std::array<long double, 4> squares{};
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
            squares[d] += std::norm(rhs);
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
        {static_cast<core::Index>(count / 2), 4, static_cast<core::Index>(n), 5,
         numerics::linear::EstimateAdmission{UINT64_C(2) << 30U}},
        {ls::Norm::L2, 1e-12, 0., 1e-12, core::ObservationId{20}, core::ObservationId{21}},
        core::RhsGeneration{3},
        core::NumericalGeneration{4},
        6e-9,
        1e-13,
        .99e-11 * static_cast<double>(std::sqrt(*std::ranges::min_element(squares))) / 20.,
        0.};
    solving.certified_closed_contour = true;
    solving.contour_workers = 4;
    solving.solver_limits.dense_residual_workers = 4;
    const c::DiscreteNonpenetrationLimits action{
        {core::Precision::TwoWord, 1e-12},
        {core::Precision::TwoWord, 1e-12, 1e-12},
        {caps.geometry,
         {metadata, 1000000000},
         15'000'000'000'000ULL},
        15'000'000'000'000ULL,
        50'000'000'000'000'000ULL};
    const std::array<std::span<const c::HarmonicCirculationRhs>, 4> drives{
        drive[0], drive[1], drive[2], drive[3]};
    std::ifstream age_file{std::getenv("UVLAS_FORMAL_AGES")};
    REQUIRE(age_file);
    const std::vector<double> ages{std::istream_iterator<double>{age_file}, {}};
    REQUIRE_FALSE(ages.empty());
    const c::CaseWingHarmonicRequest request{
        {{c::CaseWingHarmonicGroup{1, 2}, {3, 4}}}, drives, omega, ages, 16 * ages.size(), pairs};
    const auto budget = projection(core::Precision::TwoWord);
    const c::CaseWingHarmonicProjection loading{
        budget.representation, budget.exact, budget.position[0], budget.velocity, budget.position};
    const auto solve = [&] {
        return c::solve_case_wing_harmonic(source, prepared, run.context, request, loading,
                                           caps.chart, action, solving, run.memory);
    };

    std::cout << "accepted_original_row_absolute_m_s="
              << std::setprecision(17) << solving.original_absolute * 20. << std::endl;
    const auto result = take(solve());
    const auto& solved = result.solved;
    REQUIRE(solved.residual.size() == count * 4);
    REQUIRE(solved.drive_loads.size() == 4);
    REQUIRE(solved.solution.values().shape().rows == static_cast<core::Index>(count / 2));
    REQUIRE(solved.physical_values().shape().rows == static_cast<core::Index>(count));
    CHECK(solved.original_coefficients.size() == 0);
    std::cout << "solved=1 numerical_bytes=" << run.memory.allocated_bytes()
              << " elapsed_seconds=" << elapsed() << " steps=" << solved.used_steps << std::endl;
    const auto output_path = std::getenv("UVLAS_FORMAL_OUTPUT");
    REQUIRE(output_path != nullptr);
    std::ofstream output{output_path, std::ios::binary};
    REQUIRE(output);
    const auto words = [](const a::ScaledEnclosure& box) -> Json {
        const auto middle = box.center();
        const auto high = std::get<a::DoubleWord>(middle);
        return Json::array({high.high, high.low, box.radius(), box.exponent()});
    };
    Json report{{"case", {5, m, n}}, {"rows", count}, {"omega", omega},
                {"drives", Json::array()}};
    const auto& gamma = std::get<numerics::TwoWord<std::complex<double>>>(
        solved.physical_values().storage());
    for (std::size_t d = 0; d < drive.size(); ++d) {
        Json item{{"loads", Json::array()}, {"circulation", Json::array()},
                  {"original_residual_l2_upper", 0.}};
        const auto& group = require_value(solved.drive_loads.values()[d]);
        REQUIRE(group.groups.size() == 2);
        auto sum = 0.L;
        for (std::size_t i = 0; i < count; ++i) {
            const auto k = d * count + row[i];
            const auto h = gamma.hi.values()[k], l = gamma.lo.values()[k];
            item["circulation"].push_back(Json::array({h.real(), h.imag(), l.real(), l.imag()}));
            const auto& residual = require_value(solved.residual.values()[k]);
            CHECK(residual.face == prepared.cells()[row[i]].face);
            sum += std::norm(Complex{std::abs(center(residual.real)) + radius(residual.real),
                                     std::abs(center(residual.imaginary)) + radius(residual.imaginary)});
        }
        item["original_residual_l2_upper"] = std::sqrt(sum / squares[d]);
        CHECK(item["original_residual_l2_upper"].get<double>() < 1e-11);
        for (const auto& wing : group.groups.values()) {
            const auto& t = require_value(wing).totals;
            item["loads"].push_back({{"Fz", {words(t.force_real[2]), words(t.force_imaginary[2])}},
                                      {"My", {words(t.moment_real[1]), words(t.moment_imaginary[1])}}});
        }
        report["drives"].push_back(std::move(item));
    }
    output << report.dump() << '\n';
    REQUIRE(output.good());
}
