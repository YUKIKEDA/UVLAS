#include "structure/pg_wing_mass.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas::structure::shell;
using S = Scalar;
using uvlas::numeric::Code;
const WingSkin main_skin{0,        0,       S("1.2"),  S(".4"), S(1) / 6, S(0x1.74b49cf3902d4p-2),
                         S(".04"), S(".2"), S(".001"), 1600};
const WingSkin tail_skin{
    S("1.2"), S(".15"), S(".5"),    S(".16"), S(".096"), S(0x1.665a8349d55e1p-4),
    0,        S(".10"), S(".0006"), 1600};
const std::array ribs{WingRib{S(".3"), S(".1"), S(".9")}, WingRib{S(".6"), S(".1"), S(".9")},
                      WingRib{S(".9"), S(".1"), S(".9")}};
const WingBox box{S(".65"), S(".0008"), S(".025"), 2700, ribs};
void compare(const MassMoments& mass, const std::array<const char*, 10>& expected) {
    const auto& x = mass.first;
    const auto& q = mass.second;
    const std::array values{mass.mass, x[0],    x[1],    x[2],    q[0][0],
                            q[0][1],   q[0][2], q[1][1], q[1][2], q[2][2]};
    for (unsigned i = 0; i < values.size(); ++i) {
        CAPTURE(i);
        const S target(expected[i]);
        REQUIRE(abs(values[i] - target) < abs(target) * S("1e-28"));
    }
    REQUIRE(q[1][0] == q[0][1]);
    REQUIRE(q[2][0] == q[0][2]);
    REQUIRE(q[2][1] == q[1][2]);
}
} // namespace

TEST_CASE("A5 shell mass includes both clipped web ends and only the retained rib material",
          "[CN-D06][SH-D07]") {
    const auto main = pg_wing_mass(main_skin, box);
    const auto tail = pg_wing_mass(tail_skin, std::nullopt);
    REQUIRE(main);
    REQUIRE(tail);
    REQUIRE(main->ribs.size() == 3);
    REQUIRE(tail->ribs.empty());
    REQUIRE(tail->web.mass == 0);
    const auto total = pg_mass_sum(std::array{main->total, tail->total});
    REQUIRE(total);
    // Decimal reference and refinement check: docs/verification/G5/wing_mass.py
    REQUIRE(abs(main->root_cut_volume - S("7.38823444711334462784021892626377e-10")) < S("1e-38"));
    REQUIRE(abs(main->tip_cut_volume - S("3.25791029244143360743067435591602e-10")) < S("1e-38"));
    compare(main->skin,
            {"5.76762888528039077530248319370770e-1", "2.01685159347319151365316881170405e-1",
             "3.07564812190884009233668563969775e-1", "1.42246820707544458454884960701399e-2",
             "8.05837371727651915999584810613180e-2", "1.26252057635706593974496079667442e-1",
             "5.65891812641465539941456985609830e-3", "2.30658315590849194105371815825699e-1",
             "1.00258574844052629633926945765738e-2", "4.41673359855817813262292782125644e-4"});
    compare(tail->skin,
            {"6.52820925494185543068488911086511e-2", "8.41676408844957933790536299594165e-2",
             "1.53604330513822882694532671011635e-2", "9.81306502633805498281063328094101e-3",
             "1.08622472706320655588745970350270e-1", "1.98572231190470316327945464145718e-2",
             "1.26518771774516645732435648520101e-2", "4.96013038934729445729488568014620e-3",
             "2.30835937286261081401213890247331e-3", "1.47508260835551296945073953002961e-3"});
    compare(main->web,
            {"6.68809667081398088763199292119740e-2", "2.76475680029078376458378909132643e-2",
             "4.01292491358754622271997199449460e-2", "1.01970146705937121964988167412386e-3",
             "1.19535222967473786164501006260338e-2", "1.86403097869028002442240572539162e-2",
             "4.94254555647505256502378557720529e-4", "3.21029772057079629440324564669448e-2",
             "8.96319199168472329789643234675198e-4", "2.91166431635394659863111303368496e-5"});
    compare(main->ribs[0],
            {"1.50754107725551870075557043650979e-2", "4.28195618792014759635384469066937e-3",
             "4.52262323176655610226671130952937e-3", "5.75206018650601692245012123758527e-5",
             "1.31488953752524356728991723360573e-3", "1.28458685576811617656040285511986e-3",
             "1.63359466386249945445168130505078e-5", "1.35678777355187470028998712916304e-3",
             "1.72562080294126914437440912519497e-5", "1.02528574450294868201247322525035e-6"});
    compare(main->ribs[1],
            {"1.29154107725551870075557043650979e-2", "4.75580015136694833610182998935412e-3",
             "7.74924646353311220453342261905874e-3", "1.87758687838295614015020660397650e-4",
             "1.81333037958297680482975020277250e-3", "2.85348009021224089931534744153152e-3",
             "6.91365379351349345776536839588531e-5", "4.64954856694177519233002730773947e-3",
             "1.12655236811020657572340377986739e-4", "3.41177907700372527150613956995511e-6"});
    compare(main->ribs[2],
            {"1.07554107725551870075557043650979e-2", "4.86593869120475084120843903097971e-3",
             "9.67986969529966830680013392858810e-3", "2.73792641742328926650520211892226e-4",
             "2.23737404506832547676243840267572e-3", "4.37934482147634765474184457580079e-3",
             "1.23867930208785494729372728672751e-4", "8.71188329939160934573009427203353e-3",
             "2.46413398122285152938887779521482e-4", "7.53375285106469846041270415677458e-6"});
    compare(*total,
            {"7.47672180103263001736084252786689e-1", "3.27404063265214629163872515754089e-1",
             "3.85006233768741096343921818873061e-1", "2.55765204955975567578390531098705e-2",
             "2.06525326138009771654036657876675e-1", "1.73267002309113130582132278208382e-1",
             "1.90143902742963706530120564915110e-2", "2.82439642825789710745049266681726e-1",
             "1.36068608993990646091494489624825e-2", "1.95784342904744162111327475944408e-3"});
}
TEST_CASE("Projected footprint and assembly reject ambiguous geometry or invalid data",
          "[CN-D06][N4-08]") {
    const auto rejected = [](const auto& result, Code code) {
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error().code == code);
    };
    auto s = main_skin;
    s.thickness = 0;
    rejected(pg_wing_mass(s, box), Code::InvalidInput);
    s = main_skin;
    s.z = std::numeric_limits<S>::quiet_NaN();
    rejected(pg_wing_mass(s, box), Code::Nonfinite);
    s = main_skin;
    s.camber = 2;
    rejected(pg_wing_mass(s, box), Code::Unsupported);
    std::stop_source stop;
    stop.request_stop();
    rejected(pg_wing_mass(main_skin, box, stop.get_token()), Code::Cancelled);
    auto w = box;
    w.web_fraction = S(".9999");
    rejected(pg_wing_mass(main_skin, w), Code::Unsupported);
    auto pieces = ribs;
    pieces[1].y = pieces[0].y;
    w = box;
    w.ribs = pieces;
    rejected(pg_wing_mass(main_skin, w), Code::Unsupported);
    pieces[0].start_fraction = S(".66");
    rejected(pg_wing_mass(main_skin, w), Code::Unsupported);
    rejected(pg_mass_sum({}), Code::InvalidInput);
    MassMoments m{};
    REQUIRE_FALSE(pg_wing_inertia(m));
    m.mass = 1;
    REQUIRE_FALSE(pg_wing_inertia(m));
    m.second[0][2] = 1;
    REQUIRE_FALSE(pg_wing_inertia(m));
    m.second[0][2] = 0;
    m.second[2][2] = std::numeric_limits<S>::infinity();
    rejected(pg_mass_sum(std::array{m}), Code::Nonfinite);
}

TEST_CASE(
    "Front spar integrates arc length and both rectangular section axes over three rib notches",
    "[BM-D02][CN-D06]") {
    auto w = box;
    w.spar = WingSpar{S(".25"), S(".004"), S(".025"), S(".0125")};
    const auto main = pg_wing_mass(main_skin, w);
    const auto tail = pg_wing_mass(tail_skin, std::nullopt);
    REQUIRE(main);
    REQUIRE(tail);
    REQUIRE(main->ribs.size() == 3);
    const auto total = pg_mass_sum(std::array{main->total, tail->total});
    REQUIRE(total);
    // docs/verification/G5/wing_mass.py integrates the material span
    // and four section points rather than the two principal moments.
    compare(main->spar,
            {"3.40616690766003399009963153836970e-1", "9.99332117612120649252006835409186e-2",
             "2.04377330276584324576057775511133e-1", "4.93906738027421540604622116547420e-3",
             "3.35657318806320485413681302283011e-2", "7.31358846707259124764253463131190e-2",
             "1.92643849006015692873917059014738e-3", "1.63505165057656521833107073171824e-1",
             "4.44466613479334988993646715105916e-3", "1.43053857117236070609171015676206e-4"});
    compare(main->ribs[0],
            {"1.48484689162649583508796303951929e-2", "4.23731875131512418400786057763538e-3",
             "4.45454067487948750526388911855786e-3", "5.67051994624587231444420806913744e-5",
             "1.30610941706556103907633614124400e-3", "1.27119562088558675712317710060936e-3",
             "1.61755524357241755996915487712146e-5", "1.33636299438218845237694544914765e-3",
             "1.70115868774403003607552619655398e-5", "1.01053568951191176654365915666568e-6"});
    compare(main->ribs[1],
            {"1.26884689162649583508796303951929e-2", "4.68921946378592437707746916027664e-3",
             "7.61308134975897501052777823711572e-3", "1.84496556577444805823083028682532e-4",
             "1.79379645966122689484632739177349e-3", "2.81353167376260412816730042348473e-3",
             "6.81794767194628474151973726131067e-5", "4.56784948657372720711444565584972e-3",
             "1.10697957615754091459364830768907e-4", "3.35306800518759367671831679866868e-6"});
    compare(main->ribs[2],
            {"1.05284689162649583508796303951929e-2", "4.77741475264772633550570148585874e-3",
             "9.47562202463846251579166735567358e-3", "2.68041233426559823318296819856590e-4",
             "2.20284289283993000338639628942037e-3", "4.29967327287400320387595026459161e-3",
             "1.21624451404674662926258958733246e-4", "8.52806038369295846501027933368651e-3",
             "2.41237130191772754967356579364053e-4", "7.37617426802643170731023535397267e-6"});
    compare(*total,
            {"1.08760804530039571477601918471394e+0", "4.27137532963683622212000116807775e-1",
             "5.88975068704003009337962661238365e-1", "3.05057589338925508062810541199095e-2",
             "2.40028212826031992283831742088360e-1", "2.46269875779904532417106457437734e-1",
             "2.09374678301338438438408317360938e-2", "4.45658861108209847464307901583298e-1",
             "1.80441488659146631439184205368800e-2", "2.10066624645483225645908666947761e-3"});

    w.spar->fraction = S(".649");
    REQUIRE_FALSE(pg_wing_mass(main_skin, w));
    w.spar->fraction = S(".10");
    REQUIRE_FALSE(pg_wing_mass(main_skin, w));
    w.spar->width = 0;
    REQUIRE_FALSE(pg_wing_mass(main_skin, w));
}
