#include "aero/kinematics.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <limits>

namespace uvlas::aero {
namespace {
struct MotionFixture {
    const std::array<Point, 2> points{Point{{99}, {4}, 1, {}, {}, PointId{0}},
                                      Point{{0}, {4}, 1, {}, {}}};
    Topology::Owner topology = Topology::build({points, {}, {}, {}}).value();
    std::array<Dof, 2> dofs{Dof{{1}, {2}, {0}, 7, {1, 0}}, Dof{{3}, {1}, {4}, 7, {0, 0}}};
    std::array<numeric::Index, 7> offsets{0, 2, 2, 2, 4, 4, 4};
    std::array<Derivative, 4> jacobian{Derivative{{1}, {1.5, -.5}}, Derivative{{3}, {2, 0}},
                                       Derivative{{1}, {1, 0}}, Derivative{{3}, {2, 0}}};
    std::array<Position, 2> time{};
    std::array<std::uint32_t, 14> limbs{};
    std::array<Velocity, 6> asserted{};
    MotionFixture() {
        for (auto& p : time) {
            p[0] = {0x1p-200, 0x1p-400};
            p[1] = {-0., 0.};
        }
        // Multiply each term by 2^4296. Bits are 3896, 4096 and 4296.
        limbs[0] = 1u << 24;
        limbs[7] = 1u;
        limbs[13] = 1u << 8;
        asserted[0] = asserted[3] = Velocity{1, 121, limbs};
    }
    Motion motion() const {
        return {dofs, offsets, jacobian, time, asserted};
    }
    auto run() const {
        return Kinematics::check(topology, motion());
    }
};

TEST_CASE("The owner stores the full velocity including both low terms", "[TR-01][UW-D06][1.7]") {
    const auto result = MotionFixture{}.run();
    REQUIRE(result);
    const auto& motion = **result;
    const auto owner = motion.velocity(3).value();
    const auto alias = motion.velocity(0).value();
    REQUIRE(owner.limbs.size() == 14);
    CHECK(alias.limbs.data() == owner.limbs.data());
    CHECK(owner.first == 121);
    CHECK(owner.sign == 1);
    CHECK(owner.limbs.front() == 1u << 24);
    CHECK(owner.limbs[7] == 1);
    CHECK(owner.limbs.back() == 1u << 8);
    CHECK(motion.motion().assertions[3].limbs.data() == owner.limbs.data());
    CHECK(motion.motion().dofs[0].version == 7);
    CHECK(motion.velocity(1)->limbs.empty());
    CHECK_FALSE(motion.velocity(-1));
    CHECK_FALSE(motion.velocity(6));
}

TEST_CASE("Only identical full sparse rows and verified velocities qualify",
          "[TR-01][UW-D06][1.7]") {
    MotionFixture f;
    SECTION("zero velocity must not hide a different derivative") {
        f.jacobian[1].coefficient.lo = 0x1p-900;
    }
    SECTION("different explicit rate") {
        f.time[0][1].lo = 0x1p-800;
    }
    SECTION("compensating time term cannot hide a different Jacobian") {
        f.jacobian[0].coefficient = {2, 0};
        f.time[0][0] = {-1, 0};
        f.time[1][0] = {0, 0};
        auto input = f.motion();
        input.assertions = {};
        CHECK_FALSE(Kinematics::check(f.topology, input));
        return;
    }
    SECTION("different velocity assertion") {
        f.asserted[0].sign = -1;
    }
    SECTION("assertion lost a low bit") {
        f.limbs[0] = 0;
    }
    SECTION("unresolved DOF") {
        f.jacobian[2].column = {2};
    }
    SECTION("duplicate column") {
        f.jacobian[3].column = {1};
    }
    SECTION("unsorted layout") {
        std::swap(f.dofs[0], f.dofs[1]);
    }
    SECTION("explicit zero") {
        f.jacobian[2].coefficient = {1, -1};
    }
    SECTION("negative sparse offset") {
        f.offsets[1] = -1;
    }
    SECTION("invalid endpoint") {
        f.offsets[6] = 3;
    }
    SECTION("nonfinite data") {
        f.dofs[1].velocity.lo = std::numeric_limits<double>::infinity();
    }
    SECTION("missing owner") {
        f.topology.reset();
    }
    CHECK_FALSE(f.run());
}

TEST_CASE("Exact velocity products cover underflow, cancellation and signs", "[TR-01][1.7]") {
    MotionFixture f;
    const auto tiny = std::numeric_limits<double>::denorm_min();
    const auto large = std::numeric_limits<double>::max();
    f.time = {};
    f.dofs[0].velocity = {tiny, 0};
    for (auto i : {0u, 2u})
        f.jacobian[i].coefficient = {-tiny, 0};
    auto input = f.motion();
    input.assertions = {};
    const auto underflow = Kinematics::check(f.topology, input);
    REQUIRE(underflow);
    const auto small = (*underflow)->velocity(3).value();
    REQUIRE(small.limbs.size() == 1);
    CHECK(small.sign == -1);
    CHECK(small.first == 67);
    CHECK(small.limbs[0] == 16u);
    for (auto& d : f.dofs)
        d.velocity = {large, large};
    for (auto& term : f.jacobian)
        term.coefficient = term.column.value == 1 ? numeric::WordPair{large, large}
                                                  : numeric::WordPair{-large, -large};
    const auto cancel = Kinematics::check(f.topology, input);
    REQUIRE(cancel);
    CHECK((*cancel)->velocity(0)->sign == 0);
    std::stop_source stop;
    stop.request_stop();
    const auto stopped = Kinematics::check(f.topology, input, stop.get_token());
    REQUIRE_FALSE(stopped);
    CHECK(stopped.error().code == numeric::Code::Cancelled);
}
} // namespace
} // namespace uvlas::aero
