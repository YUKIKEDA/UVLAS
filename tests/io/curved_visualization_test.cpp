#include "exact_polynomial_detail.hpp"
#include "visualization_series.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <uvlas/structure/pg_shell_material.hpp>

namespace {
using namespace uvlas;
using namespace uvlas::io::detail;
namespace pg = uvlas::structure;
using Side = VisualizationLayerSide;
using Basis = VisualizationBasis;
using Measure = VisualizationMeasure;
using Contribution = VisualizationContribution;

constexpr std::uint64_t bytes = 64ULL << 20U;
constexpr std::array<VisualizationTriangle, 4> triangles{
    {{0, 3, 1}, {1, 3, 4}, {1, 4, 2}, {2, 4, 5}}};

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw std::runtime_error("Curved visualization failed: " +
                                 std::to_string(static_cast<unsigned>(result.error().code)));
    return std::move(*result);
}

struct Sample {
    std::array<VisualizationPoint, 6> points{};
    std::array<VisualizationSymmetric, 6> green{}, second{}, cauchy{};
    std::array<VisualizationMatrix, 6> first{};
    std::array<VisualizationTensorField, 4> fields{};
};

void populate(Sample& sample, double quarter_metres, bool upper, double young,
              core::ResourcePlan& memory) {
    const pg::PgReferenceLimits limits{{256, 256, 256, 8, 8, 8192, 32768,
                                        pg::ExactEstimateAdmission{bytes},
                                        pg::ExactTimingMode::Disabled},
                                       100'000,
                                       100'000,
                                       {}};
    const auto q = [&](double value) {
        return take(pg::ExactRational::from_binary64(value, limits.algebra, memory));
    };
    const auto one = q(1), zero = q(0), modulus = q(young);
    const auto law = take(pg::PgShellElasticLaw::prepare(pg::PgIsotropicElasticity{modulus, zero},
                                                         one, limits, memory));
    const std::array<pg::PgReferenceScalar, 6> initial;
    const std::array<pg::ExactRational, 6> error;
    const std::array<pg::ExactRational, 9> axes{q(1), q(0), q(0), q(0), q(1),
                                                q(0), q(0), q(0), q(1)};
    // Double the axial length and rotate by +90 degrees about world z.
    pg::PgShellTensorEnclosure f;
    f[1] = {q(-2), q(-2)};
    f[3] = {q(1), q(1)};
    f[8] = {q(1), q(1)};
    const auto response = take(pg::enclose_pg_shell_material_point(
        law, {one, initial, error}, pg::PgShellExplicitAxes{axes}, f, limits, memory));
    const auto exact = [&](const pg::PgMaterialEnclosure& entry) {
        const auto value = pg::detail::ExactFactory::value(entry.lower).convert_to<double>();
        if (entry.lower != entry.upper || entry.lower != q(value))
            throw std::runtime_error("Expected an exactly representable component");
        return value;
    };
    VisualizationMatrix first{};
    VisualizationSymmetric green{}, second{}, cauchy{};
    constexpr std::array<std::size_t, 6> slots{0, 4, 8, 5, 2, 1};
    for (std::size_t i = 0; i < first.size(); ++i)
        first[i] = exact(response.first_pk_world_pascal[i]);
    for (std::size_t i = 0; i < slots.size(); ++i) {
        green[i] = exact(response.green_material_mandel[i]);
        // The axial stretch has no shear. Never encode nonzero Mandel shear as tensor shear.
        if (i >= 3 && green[i] != 0)
            throw std::runtime_error("Unexpected shear strain");
        second[i] = exact(response.second_pk_world_pascal[slots[i]]);
        cauchy[i] = exact(response.cauchy_world_pascal[slots[i]]);
    }
    sample.green.fill(green);
    sample.second.fill(second);
    sample.first.fill(first);
    sample.cauchy.fill(cauchy);
    sample.fields = {{{Measure::Green, Basis::Material, Contribution::Total,
                       std::span<const VisualizationSymmetric>{sample.green}},
                      {Measure::SecondPk, Basis::World, Contribution::Elastic,
                       std::span<const VisualizationSymmetric>{sample.second}},
                      {Measure::FirstPk, Basis::World, Contribution::Elastic,
                       std::span<const VisualizationMatrix>{sample.first}},
                      {Measure::Cauchy, Basis::World, Contribution::Elastic,
                       std::span<const VisualizationSymmetric>{sample.cauchy}}}};
    constexpr std::array<double, 3> x{5, 3, 0}, z{0, 4, 5};
    for (std::size_t i = 0; i < sample.points.size(); ++i) {
        const auto j = i % x.size();
        const auto a = quarter_metres * x[j] / 20;
        const auto b = quarter_metres * z[j] / 20;
        const auto y = i < x.size() ? 0.0 : 1.0;
        sample.points[i] = {
            {a, y, b}, {-2 * y, a, b},   {x[j] / 5, 0, z[j] / 5}, {0, x[j] / 5, z[j] / 5}, 0.5,
            0.5,       upper ? 1.0 : 0.0};
    }
}

VisualizationSeries generate(core::ResourcePlan& memory) {
    std::array<Sample, 4> samples{};
    std::array<VisualizationPart, 4> parts{};
    for (std::size_t i = 0; i < parts.size(); ++i) {
        const bool upper = i % 2 == 1;
        populate(samples[i], i == 0 ? 7.0 : i == 3 ? 9.0 : 8.0, upper, i < 2 ? 8.0 : 20.0, memory);
        parts[i] = {{core::ComponentId{9007199254740993ULL}, core::LayerId{i < 2 ? 7U : 8U},
                     upper ? Side::Upper : Side::Lower},
                    samples[i].points,
                    triangles,
                    samples[i].fields};
    }
    const std::array frames{VisualizationFrame{0.125, core::AcceptedStateId{7}, 1, parts}};
    return take(encode_visualization_series(frames, {1, 5, 24, 16, 65536}, memory));
}
} // namespace

TEST_CASE("Emit separate cylindrical faces for independent XML inspection",
          "[IO4-05][V-MAT][V-USE][integration][verification]") {
    uvlas::core::ResourcePlan memory{bytes};
    const auto result = generate(memory);
    REQUIRE(result.size() == 5);
    for (std::size_t i = 0; i < result.size(); ++i) {
        const auto file = result.at(i);
        if (!file)
            throw std::runtime_error("Missing visualization file");
        const std::string name{file->name};
        REQUIRE_FALSE(std::filesystem::exists(name));
        std::ofstream out{name, std::ios::binary};
        out << file->text;
        out.close();
        REQUIRE(out.good());
    }
}
