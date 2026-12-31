// Use the original build and headers to restore a checkpoint. Only the
// read-only diagnostic is linked from the newer source tree.
#include "export_support.hpp"
#include "io/flutter_conjugates.hpp"

int main(int argc, char** argv) try {
    if (argc != 3)
        return 2;
    const fs::path dir = argv[1], selected = dir / "history" / argv[2];
    const auto t = numeric::ExecutionBudget::Clock::now();
    auto owner = take(app::load_case(dir / "case.json"));
    const auto session = take(app::prepare_flutter_session(owner, dir / "source.si", &selected, t));
    if (!session.loaded || !session.restored)
        return 3;
    const std::stop_token stop;
    for (const auto& point : session.restored->track.points()) {
        structure::trace_detail::Work work{{10000, 1000000, 1ULL << 28, 100000000, 32768}, stop};
        const auto inventory = take(io::inspect_conjugates(point.roots, work));
        if (point.roots.size() != 2 || inventory.nonreal.size() != 1 || !inventory.real.empty())
            return 4;
        const auto& family = inventory.nonreal.front();
        if (!family.balanced() || family.positive.size() != 1)
            return 5;
        const bool exact = family.direction == io::DirectionEvidence::ExactConjugate;
        std::cout << point.trial.speed << ' ' << point.roots.front().pair.vector.size() << ' '
                  << family.positive.front() << ' ' << family.negative.front() << ' '
                  << (exact ? "exact" : "unresolved") << '\n';
    }
    return std::cout ? 0 : 6;
} catch (const numeric::Failure& e) {
    std::cerr << e.operation.data() << " " << static_cast<unsigned>(e.code) << '\n';
    return 7;
}
