#include "io/flutter_loads.hpp"
#include "numeric/multiplier_rates.hpp"
#include "numeric/subspace_angle.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string_view>
#include <vector>
using namespace uvlas::numeric;
using J = nlohmann::json;
using Q = boost::multiprecision::cpp_rational;
struct Fields {
    std::array<std::vector<MassField::Triple>, 4> entries;
    Multiplier z;
    uvlas::io::CheckedMode mode{};
    explicit Fields(const J& root) {
        const auto v = root.at("z").get<std::array<double, 4>>();
        z = {{v[0], v[1]}, {v[2], v[3]}};
        auto t = root.at("stamp").get<std::array<std::uint64_t, 8>>();
        mode.pair.stamp = {t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7]};
        mode.pair.side = PairSide::Right;
        mode.pair.eigenvalue = z;
        for (std::size_t a = 0; a < 2; ++a) {
            auto& load = a ? mode.endpoint_loads.imag : mode.endpoint_loads.real;
            auto k = root.at("keys").at(a).get<std::array<std::uint64_t, 5>>();
            load.key = {k[0], k[1], k[2], k[3], k[4]};
            for (std::size_t h = 0; h < 3; ++h) {
                auto x = root.at("origins").at(a).at(h).get<std::array<double, 2>>();
                load.origin[h] = {x[0], x[1]};
            }
            for (std::size_t h = 0; h < 6; ++h) {
                const auto& x = root.at("loads").at(a).at(h);
                load.local[h] = {{x.at(0).get<double>(), x.at(1).get<double>()},
                                 x.at(2).get<double>(),
                                 x.at(3).get<int>()};
                load.mapping[h] = x.at(4).get<double>();
                load.solve[h] = x.at(5).get<double>();
            }
        }
        for (std::size_t i = 0; i < 4; ++i) {
            for (const auto& row : root.at("fields").at(i)) {
                auto& a = entries[i].emplace_back();
                for (std::size_t k = 0; k < 3; ++k)
                    a[k] = Q(row.at(k).get<std::string>());
            }
        }
    }
    MassField field() const {
        return {entries[0], entries[1], entries[2], entries[3]};
    }
};
template <class T>
T take(Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
int main(int argc, char** argv) try {
    const bool duration = argc == 4 && std::string_view(argv[3]) == "--duration";
    if (argc != 3 && !duration)
        return 2;
    const auto a = J::parse(std::ifstream(argv[1])), b = J::parse(std::ifstream(argv[2]));
    const bool first = a.at("step") == "1/4" && b.at("step") == "1/8";
    const bool next = a.at("step") == "1/8" && b.at("step") == "1/16";
    const bool valid = duration ? a.at("step") == "1/4" && b.at("step") == "1/4" &&
                                      a.at("case_digest") != b.at("case_digest") &&
                                      a.at("si_digest") != b.at("si_digest")
                                : first || next;
    if (a.at("environment") != b.at("environment") || !valid || a.at("mac") != "0" ||
        b.at("mac") != "0" || a.at("angle") != "1" || b.at("angle") != "1")
        return 3;
    const Q step(1, first || duration ? 4 : 8);
    const auto growth_change = duration ? same_step_growth : half_step_growth;
    const auto phase_change = duration ? compare_same_step : compare_half_step;
    auto& l = a.at("points").back();
    auto& r = b.at("points").back();
    for (const auto key : {"branch", "attempt", "parent", "speed"})
        if (l.at(key) != r.at(key))
            return 4;
    const auto fields = [](const J& p) {
        std::vector<Fields> v;
        for (auto& root : p.at("roots"))
            v.emplace_back(root);
        return v;
    };
    auto c = fields(l), f = fields(r);
    std::vector<MassField> left, right;
    for (auto& m : c)
        left.push_back(m.field());
    for (auto& m : f)
        right.push_back(m.field());
    const SubspaceLimits limits{{100000, 100000000}, 32768, 1ULL << 28};
    const auto groups = take(mass_mac_groups(left, right, 0, limits.search, limits.bits));
    J out;
    out["speed"] = l.at("speed");
    for (const auto& g : groups) {
        J group;
        group["coarse"] = g.reference;
        group["fine"] = g.observed;
        std::vector<MassField> u, v;
        for (auto i : g.reference)
            u.push_back(left.at(i));
        for (auto j : g.observed)
            v.push_back(right.at(j));
        const auto angle = take(subspace_angle(u, v, {1, AngularUnit::Radians}, limits));
        group["angle"] = std::array{"within", "exceeds", "unresolved", "deficient"}.at(
            static_cast<std::size_t>(angle));
        for (auto i : g.reference)
            for (auto j : g.observed) {
                J one;
                one["indices"] = {i, j};
                auto loads = take(uvlas::io::flutter_detail::compare_endpoint_loads(
                    c.at(i).mode, left.at(i), f.at(j).mode, right.at(j),
                    {100000, 100000, 1ULL << 28, 100000000, 32768}));
                auto channel = [](const uvlas::io::LoadChannel& x) {
                    J value;
                    auto bound = [](const uvlas::io::LoadInterval& t) {
                        return J::array({t.lower.str(), t.upper.str()});
                    };
                    if (x.mac)
                        value["mac"] = bound(*x.mac);
                    if (x.transfer) {
                        value["real"] = bound(x.transfer->real);
                        value["imag"] = bound(x.transfer->imag);
                    }
                    return value;
                };
                one["force"] = channel(loads.force);
                one["moment"] = channel(loads.moment);
                auto growth = growth_change(c.at(i).z, f.at(j).z, step, {});
                if (growth)
                    one["growth_difference"] = J::array({growth->lower.str(), growth->upper.str()});
                else if (growth.error().code != Code::EigenCoverageUnresolved)
                    throw growth.error();
                auto phase = phase_change(c.at(i).z, f.at(j).z, step, {});
                if (phase) {
                    one["turns"] = phase->coarse_turns;
                    auto bounds = [](const RateInterval& x) {
                        return J::array({x.lower.str(), x.upper.str()});
                    };
                    one["coarse_hz"] = bounds(phase->coarse_hz);
                    one["fine_hz"] = bounds(phase->fine_hz);
                    one["delta_rad_s"] = bounds(phase->angular_difference);
                } else if (phase.error().code != Code::EigenCoverageUnresolved)
                    throw phase.error();
                group["pairs"].push_back(std::move(one));
            }
        out["groups"].push_back(std::move(group));
    }
    std::cout << out.dump() << '\n';
    return std::cout ? 0 : 4;
} catch (const Failure& e) {
    std::cerr << e.operation.data() << " " << static_cast<int>(e.code) << '\n';
    return 5;
}
