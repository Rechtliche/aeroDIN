// test_flutter.cpp — нестационарная аэродинамика, флаттер и дивергенция против опубликованных и точных решений:
//  1) функции Бесселя J₀, J₁, Y₀, Y₁ — против std::cyl_bessel_j / std::cyl_neumann (где есть), C(k) Теодорсена —
//     таблица (Bisplinghoff, Ashley, Halfman): C(0.1) = 0.8319 − 0.1723i, пределы k → 0 и k → ∞;
//  2) крыло Goland, полосы Теодорсена, p-k: флаттер на уровне моря 137.2 м/с, 70.7 рад/с (Goland & Luke 1948),
//     на 20 000 фт (ρ 0.6526) 174.9…177.0 м/с (UM/NAST, Aeroflex); допуск 2 %;
//  3) дивергенция однородного крыла: q_D = GJ·(π/2L)²/(2π·c·e), e = (x_ea − 0.25)·c (точное решение
//     ОДУ кручения с аэродинамикой полос), V_D = √(2q_D/ρ) = 252.7 м/с для Goland;
//  4) без аэродинамики (ρ → 0) корни p-k = частоты балки.
#include <cmath>
#include <cstdio>

#include "support/check.hpp"
#include "vtol/physics/flutter.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
constexpr double kPi = 3.14159265358979323846;

LoadsHalf straightHalf(double L, int nStrip, double c, double xea) {
    LoadsHalf h;
    h.key = "w";
    h.surfaceId = "w";
    for (int i = 0; i < nStrip; ++i) {
        LoadStrip s;
        s.width = L / nStrip;
        s.s = (i + 0.5) * s.width;
        s.chord = c;
        s.eSpan = {0, 1, 0};
        s.eNormal = {0, 0, 1};
        s.eChord = {1, 0, 0};
        s.axisPoint = {xea * c, s.s, 0};
        s.forcePoint = {0.25 * c, s.s, 0};
        h.strips.push_back(s);
    }
    h.rootPoint = {xea * c, 0, 0};
    return h;
}

LiftingSurface golandSurface(double L, double c, double EI, double GJ, double m, double Icg) {
    LiftingSurface S;
    S.id = "w";
    WingSection a, b;
    a.chord = b.chord = c;
    b.leadingEdge = {0, L, 0};
    a.airfoil.name = b.airfoil.name = "NACA 0012";
    S.sections = {a, b};
    SurfaceStructure st;
    StructuralMember mb;
    mb.kind = StructuralMember::Kind::Explicit;
    mb.name = "goland";
    mb.sEnd = L;
    mb.EI = EI;
    mb.EIchord = 10 * EI;
    mb.GJ = GJ;
    mb.massPerLength = m;
    mb.inertiaPerLength = Icg;
    mb.xc = 0.43;
    st.members = {mb};
    st.elasticAxisXc = 0.33;
    st.massFromMembers = true;
    S.structure = st;
    return S;
}

void testTheodorsen() {
    VT_SECTION("Функции Бесселя и C(k) Теодорсена");
#if defined(__cpp_lib_math_special_functions) || defined(__STDCPP_MATH_SPEC_FUNCS__)
    double worst = 0;
    for (double x : {1e-4, 0.01, 0.1, 0.5, 1.0, 2.5, 5.0, 8.0, 11.9, 12.1, 15.0, 30.0, 100.0}) {
        double J0, J1, Y0, Y1;
        besselJY01(x, J0, J1, Y0, Y1);
        const double s = std::max(1.0, std::fabs(std::cyl_neumann(0.0, x)));
        worst = std::max({worst, std::fabs(J0 - std::cyl_bessel_j(0.0, x)), std::fabs(J1 - std::cyl_bessel_j(1.0, x)),
                          std::fabs(Y0 - std::cyl_neumann(0.0, x)) / s,
                          std::fabs(Y1 - std::cyl_neumann(1.0, x)) / std::max(1.0, std::fabs(std::cyl_neumann(1.0, x)))});
    }
    T::near("J₀, J₁, Y₀, Y₁ против std::cyl_bessel_j / cyl_neumann, x 1e−4…100", worst, 0, 1e-9);
#else
    std::printf("(std::cyl_bessel_j нет в этой библиотеке — сверка Бесселя только по таблице C(k))\n");
#endif
    const cplx c01 = theodorsenC(0.1);
    T::near("C(0.1): F = 0.8319 (таблица)", c01.real(), 0.8319, 1e-4);
    T::near("C(0.1): G = −0.1723 (таблица)", c01.imag(), -0.1723, 1e-4);
    const cplx c1 = theodorsenC(1.0);
    T::near("C(1.0): F = 0.5394 (таблица)", c1.real(), 0.5394, 1e-4);
    T::near("C(1.0): G = −0.1003 (таблица)", c1.imag(), -0.1003, 1e-4);
    T::near("C(k → 0) = 1", std::abs(theodorsenC(1e-6) - cplx(1, 0)), 0, 1e-4);
    T::near("C(k → ∞) = 0.5", std::abs(theodorsenC(200) - cplx(0.5, 0)), 0, 1e-3);
}

void testGoland() {
    VT_SECTION("Крыло Goland: флаттер (p-k) и дивергенция");
    const double L = 6.096, c = 1.8288, EI = 9.77e6, GJ = 0.99e6, m = 35.71, Iea = 8.64;
    const double xa = 0.1 * c, Icg = Iea - m * xa * xa;
    LoadsHalf h = straightHalf(L, 24, c, 0.33);
    LiftingSurface S = golandSurface(L, c, EI, GJ, m, Icg);
    BeamHalf b = buildBeam(h, S, {});
    std::vector<AeroStrip> st = aeroStrips(b);
    FlutterOptions o;
    o.nModes = 6;
    o.rho = 1.225;
    o.vMin = 20;
    o.vMax = 220;
    o.vStep = 2;
    FlutterResult r = flutterAnalysis(b, st, o);
    T::truth("флаттер найден до 220 м/с", r.flutter);
    T::truth("p-k: итерации сошлись", r.converged);
    T::rel("Goland, уровень моря: V_флаттера 137.2 м/с (Goland & Luke)", r.Vf, 137.2, 0.02);
    T::rel("Goland, уровень моря: ω_флаттера 70.7 рад/с", r.omegaF, 70.7, 0.02);
    T::truth("флаттер на ветви первого кручения (мода 2)", r.modeF == 1);
    std::printf("Goland: V_f %.2f м/с, ω_f %.2f рад/с, k %.4f, ветвь %d\n", r.Vf, r.omegaF, r.kF, r.modeF + 1);
    // дивергенция: точное решение для однородного крыла с аэродинамикой полос
    const double e = (0.33 - 0.25) * c;
    const double qD = GJ * std::pow(kPi / (2 * L), 2) / (2 * kPi * c * e);
    T::rel("Goland: V дивергенции = √(2q_D/ρ), q_D = GJ(π/2L)²/(2πce)", r.Vdiv, std::sqrt(2 * qD / 1.225), 2e-3);
    std::printf("Goland: V_div %.2f м/с (точно %.2f)\n", r.Vdiv, std::sqrt(2 * qD / 1.225));
    // 20 000 фт
    o.rho = 0.6526;
    FlutterResult r2 = flutterAnalysis(b, st, o);
    T::within("Goland, 20 000 фт: V_флаттера 174.9…177.0 м/с (±2 %)", r2.Vf, 174.9 * 0.98, 177.0 * 1.02);
    // без воздуха p-k возвращает частоты балки
    o.rho = 1e-9;
    o.vMax = 50;
    FlutterResult r0 = flutterAnalysis(b, st, o);
    T::rel("ρ → 0: ω ветви 1 = частота балки", r0.branches.at(0).omega.back(), r0.modes.at(0).omega, 1e-6);
    T::rel("ρ → 0: ω ветви 2 = частота балки", r0.branches.at(1).omega.back(), r0.modes.at(1).omega, 1e-6);
    T::truth("ρ → 0: флаттера нет", !r0.flutter);
    // число форм: 4 и 8 дают тот же флаттер (сходимость модального базиса)
    o.rho = 1.225;
    o.vMax = 220;
    o.nModes = 4;
    FlutterResult r4 = flutterAnalysis(b, st, o);
    o.nModes = 8;
    FlutterResult r8 = flutterAnalysis(b, st, o);
    T::rel("сходимость по числу форм: 4 и 8 форм", r4.Vf, r8.Vf, 5e-3);
}
}  // namespace

int main() {
    testTheodorsen();
    testGoland();
    return T::finish("test_flutter");
}
