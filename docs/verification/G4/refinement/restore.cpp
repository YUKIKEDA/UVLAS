#include "export_support.hpp"

// A selected pair may mix two different families. Never infer conjugacy
// from proximity, a passing angle or adjacent indices.
const char* relation(const io::TrackedSpectrum& p, std::size_t i, std::size_t j) {
    for (const auto& f : p.conjugates.nonreal) {
        if (f.positive.size() != 1 || f.negative.size() != 1)
            continue;
        const auto a = f.positive.front(), b = f.negative.front();
        if ((i == a && j == b) || (i == b && j == a))
            return f.direction == io::DirectionEvidence::ExactConjugate ? "exact"
                                                                        : "multiplier_only";
    }
    return "unconfirmed";
}

int main(int argc, char** argv) try {
    const bool count = argc == 5 && std::string_view(argv[4]) == "--count";
    const bool space = argc == 5 && std::string_view(argv[4]) == "--space";
    if (argc != 4 && !count && !space)
        return 2;
    const std::string_view name(argv[2]);
    if (name != "checkpoint-1" && name != "checkpoint-2" && name != "checkpoint-3")
        return 2;
    const fs::path dir = argv[1], selected = dir / "history" / argv[2];
    const auto t = numeric::ExecutionBudget::Clock::now();
    auto owner = take(app::load_case(dir / "case.json"));
    const auto session = take(app::prepare_flutter_session(owner, dir / "source.si", &selected, t));
    if (!session.loaded || !session.restored || !session.archive)
        return 3;
    const fs::path fine = argv[3], target = fine / "history" / argv[2];
    auto other = take(app::load_case(fine / "case.json"));
    const auto restored = take(app::prepare_flutter_session(other, fine / "source.si", &target, t));
    if (!restored.loaded || !restored.restored || !restored.archive ||
        session.restored->track.points().empty() ||
        session.loaded->saved.number != restored.loaded->saved.number ||
        session.loaded->saved.number != static_cast<std::uint64_t>(name.back() - '0'))
        return 3;
    const auto& trial = session.restored->track.points().back().trial;
    const auto compare = [&](io::RefinementAxis axis,
                             const numeric::RootGroup* selected = nullptr) {
        const auto comparison = take(app::compare_restored_trials(
            {owner, dir / "source.si", session}, {other, fine / "source.si", restored},
            trial.attempt, {}, axis, selected));
        const auto interval = [](const numeric::RateInterval& x) {
            return J::array({x.lower.str(), x.upper.str()});
        };
        J output;
        output["speed"] = trial.speed.str();
        const auto& match = comparison.displacement;
        for (std::size_t i = 0; i < match.groups.size(); ++i) {
            const auto& g = match.groups.at(i);
            output["groups"].push_back(
                {{"coarse", g.reference},
                 {"fine", g.observed},
                 {"angle", std::array{"within", "exceeds", "unresolved", "deficient"}.at(
                               static_cast<std::size_t>(match.angles.at(i)))},
                 {"pairs", J::array()}});
        }
        for (std::size_t i = 0; i < comparison.pairs.size(); ++i) {
            const auto& p = comparison.pairs.at(i);
            const auto loads = take(app::compare_restored_loads(comparison, session, restored, i));
            J row;
            row["indices"] = {p.coarse, p.fine};
            row["force"] = channel(loads.force);
            row["moment"] = channel(loads.moment);
            if (p.growth_difference)
                row["growth_difference"] = interval(*p.growth_difference);
            if (p.phase) {
                row["turns"] = p.phase->coarse_turns;
                row["coarse_hz"] = interval(p.phase->coarse_hz);
                row["fine_hz"] = interval(p.phase->fine_hz);
                row["delta_rad_s"] = interval(p.phase->angular_difference);
            }
            output.at("groups").at(p.group).at("pairs").push_back(std::move(row));
        }
        return output;
    };
    J report;
    if (count) {
        if (session.restored->track.points().back().roots.size() != 2 ||
            restored.restored->track.points().empty() ||
            restored.restored->track.points().back().roots.size() != 4)
            return 3;
        // Examine every two-dimensional subset. The order is not a mode assignment.
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = i + 1; j < 4; ++j) {
                const numeric::RootGroup selected{{0, 1}, {i, j}};
                auto candidate = compare(io::RefinementAxis::RequestedRoots, &selected);
                candidate["reference_conjugacy"] =
                    relation(session.restored->track.points().back(), 0, 1);
                candidate["observed_conjugacy"] =
                    relation(restored.restored->track.points().back(), i, j);
                report.push_back(std::move(candidate));
            }
    } else
        report = compare(space ? io::RefinementAxis::KrylovDimension : io::RefinementAxis::Step);
    std::cout << report.dump() << '\n';
    return std::cout ? 0 : 4;
} catch (const numeric::Failure& e) {
    std::cerr << e.operation.data() << " " << static_cast<unsigned>(e.code) << '\n';
    return 5;
}
