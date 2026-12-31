#include "app/build_info.hpp"
#include "app/catalog.hpp"
#include "app/flutter_archive.hpp"
#include "io/flutter_loads.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>
namespace fs = std::filesystem;
using namespace uvlas;
using J = nlohmann::json;
template <class T>
T take(numeric::Result<T>&& x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
J channel(const io::LoadChannel& value) {
    const auto bounds = [](const io::LoadInterval& x) {
        return J::array({x.lower.str(), x.upper.str()});
    };
    J result;
    if (value.mac)
        result["mac"] = bounds(*value.mac);
    if (value.transfer) {
        result["real"] = bounds(value.transfer->real);
        result["imag"] = bounds(value.transfer->imag);
    }
    return result;
}
J speed_links(const io::TrackedSpectrum& parent, const io::TrackedSpectrum& child) {
    if (parent.trial.attempt != child.trial.parent || parent.trial.speed != child.trial.from ||
        parent.trial.branch != child.trial.branch || parent.trial.step != child.trial.step ||
        parent.trial.source != child.trial.source ||
        parent.trial.requirements != child.trial.requirements)
        throw numeric::Failure(numeric::Code::StaleGeneration, "export.parent");
    J groups = J::array();
    for (std::size_t k = 0; k < child.from_parent.size(); ++k) {
        const auto& members = child.from_parent.at(k);
        J group;
        group["parent"] = members.reference;
        group["current"] = members.observed;
        group["angle"] = std::array{"within", "exceeds", "unresolved", "deficient"}.at(
            static_cast<std::size_t>(child.angles.at(k)));
        for (auto i : members.reference)
            for (auto j : members.observed) {
                const auto loads = take(io::compare_endpoint_loads(
                    parent, i, child, j, {100000, 100000, 1ULL << 28, 100000000, 32768}));
                J pair;
                pair["indices"] = {i, j};
                pair["force"] = channel(loads.force);
                pair["moment"] = channel(loads.moment);
                group["pairs"].push_back(std::move(pair));
            }
        groups.push_back(std::move(group));
    }
    return groups;
}
int main(int argc, char** argv) try {
    if (argc != 3)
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
    const auto& search = session.archive->search;
    J out;
    out["environment"] = J::parse(take(app::build_info()).json);
    out["step"] = search.step.str();
    out["mac"] = search.mac_minimum.str();
    out["angle"] = search.angle_coefficient.str();
    out["generation"] = session.loaded->saved.number;
    const io::TrackedSpectrum* previous = nullptr;
    for (const auto& point : session.restored->track.points()) {
        J record;
        if (previous)
            record["from_parent"] = speed_links(*previous, point);
        previous = &point;
        record["speed"] = point.trial.speed.str();
        record["attempt"] = point.trial.attempt;
        record["parent"] = point.trial.parent;
        record["branch"] = point.trial.branch;
        for (std::size_t i = 0; i < point.roots.size(); ++i) {
            const auto& root = point.roots[i];
            const auto& z = root.pair.eigenvalue;
            const auto field = point.modes.at(i).field();
            J r;
            r["z"] = {z.real.hi, z.real.lo, z.imag.hi, z.imag.lo};
            const auto& s = root.pair.stamp;
            if (root.pair.side != numeric::PairSide::Right)
                return 6;
            r["stamp"] = {s.model,  s.trial,     s.generation, s.layout,
                          s.scales, s.precision, s.transform,  s.backend};
            r["residual_upper"] = root.pair.residual_upper;
            for (const auto& part : {field.real, field.imag, field.mass_real, field.mass_imag}) {
                J rows = J::array();
                for (const auto& row : part)
                    rows.push_back({row[0].str(), row[1].str(), row[2].str()});
                r["fields"].push_back(std::move(rows));
            }
            for (const auto* load : {&root.endpoint_loads.real, &root.endpoint_loads.imag}) {
                J rows = J::array();
                for (std::size_t k = 0; k < load->local.size(); ++k) {
                    const auto& v = load->local[k];
                    rows.push_back({v.center.hi, v.center.lo, v.radius, v.exponent,
                                    load->mapping[k], load->solve[k]});
                }
                const auto& key = load->key;
                r["keys"].push_back({key.model, key.generation, key.patch, key.basis, key.trial});
                J pos = J::array();
                for (auto v : load->origin)
                    pos.push_back({v.hi, v.lo});
                r["origins"].push_back(pos);
                r["loads"].push_back(std::move(rows));
            }
            record["roots"].push_back(std::move(r));
        }
        out["points"].push_back(std::move(record));
    }
    std::cout << out.dump() << '\n';
    return std::cout ? 0 : 4;
} catch (const numeric::Failure& e) {
    std::cerr << e.operation.data() << " " << static_cast<unsigned>(e.code) << '\n';
    return 5;
}
