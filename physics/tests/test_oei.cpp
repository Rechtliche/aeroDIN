// Отказ мотора (решатель "oei", функция acai) против независимых решений.
//  1) ACAI на прямоугольнике (2D): точное расстояние до границы.
//  2) ACAI против независимого метода: минимум опорной функции зонотопа h(ξ) − ξ·G по случайным
//     направлениям ξ (2·10⁵ направлений + локальное уточнение) — тот же ρ, другим алгоритмом.
//  3) Квадрокоптер X: без отказа ρ > 0, при отказе любого ротора равновесия с управлением рысканием нет (ρ ≤ 0;
//     Du et al. 2015, Mueller & D'Andrea 2014).
//  4) Шестироторный PNPNPN (параметры Du et al.: m 1,535 кг, d 0,275 м, kμ 0,1): при отказе ротора ρ = 0 в
//     4D (Du et al.: неуправляем); в 3D (без рыскания) равновесие есть при K > mg/4 (ручной вывод: роторы
//     ±60° несут mg/4, ±120° — mg/4, противоположный — 0).
//  5) Решатель на квадрокоптере и шестироторном (вторые схемы), на tilt-tri ред. 7.4 (висение).
//  6) Полёт вперёд: однодвигательный самолёт без мотора планирует с tan γ = −D/L (силы в той же точке);
//     двухмоторный — без одного мотора держит горизонт рулём направления.
#include <cmath>
#include <cstdio>
#include <random>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/oei.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
constexpr double g0 = 9.80665;

// независимый метод: ρ ≈ min_ξ [ξ·(B·u_c − G) + Σ h_i |ξ·b_i|] по единичным ξ (опорная функция зонотопа)
double supportMin(const Matrix& B, const std::vector<double>& lo, const std::vector<double>& hi, const std::vector<double>& G) {
    const std::size_t m = B.rows(), n = B.cols();
    std::vector<double> e(m, 0.0), h(n);
    for (std::size_t j = 0; j < n; ++j) {
        h[j] = 0.5 * (hi[j] - lo[j]);
        for (std::size_t i = 0; i < m; ++i) e[i] += B(i, j) * 0.5 * (hi[j] + lo[j]);
    }
    for (std::size_t i = 0; i < m; ++i) e[i] -= G[i];
    auto f = [&](std::vector<double> x) {
        double nn = 0;
        for (double v : x) nn += v * v;
        nn = std::sqrt(nn);
        for (double& v : x) v /= nn;
        double s = 0;
        for (std::size_t i = 0; i < m; ++i) s += x[i] * e[i];
        for (std::size_t j = 0; j < n; ++j) {
            double p = 0;
            for (std::size_t i = 0; i < m; ++i) p += x[i] * B(i, j);
            s += h[j] * std::abs(p);
        }
        return s;
    };
    std::mt19937 rng(12345);
    std::normal_distribution<double> nd;
    double best = 1e300;
    std::vector<double> bx(m);
    for (int k = 0; k < 200000; ++k) {
        std::vector<double> x(m);
        for (double& v : x) v = nd(rng);
        const double v = f(x);
        if (v < best) { best = v; bx = x; }
    }
    // уточнение: случайный спуск с убывающим шагом
    double step = 0.05;
    for (int k = 0; k < 40000; ++k) {
        std::vector<double> x = bx;
        double nn = 0;
        for (double v : x) nn += v * v;
        for (double& v : x) v = v / std::sqrt(nn) + step * nd(rng);
        const double v = f(x);
        if (v < best) { best = v; bx = x; }
        if (k % 4000 == 3999) step *= 0.5;
    }
    return best;
}

// мультиротор в плоскости: роторы на радиусе d под углами φ_i, тяга вверх, spin по строке ("PNPNPN").
// Строки B: F_z, M_x, M_y, M_z (оси геометрии) — физические единицы, как у Du et al.
struct Multi { Matrix B; std::vector<double> lo, hi, G; };
Multi multirotor(int n, double d, double K, double kmu, const std::string& spins, double mg, int failed, bool yaw) {
    const int m = yaw ? 4 : 3;
    Multi s;
    int cols = 0;
    for (int i = 0; i < n; ++i) cols += (i != failed);
    s.B = Matrix(m, cols);
    int c = 0;
    for (int i = 0; i < n; ++i) {
        if (i == failed) continue;
        const double phi = 2 * kPi * i / n;
        const double x = d * std::cos(phi), y = d * std::sin(phi);
        const double w = spins[i] == 'P' ? 1.0 : -1.0;
        s.B(0, c) = 1;
        s.B(1, c) = y;       // (r × e_z)_x = y
        s.B(2, c) = -x;      // (r × e_z)_y = −x
        if (yaw) s.B(3, c) = w * kmu;
        s.lo.push_back(0);
        s.hi.push_back(K);
        ++c;
    }
    s.G.assign(m, 0.0);
    s.G[0] = mg;
    return s;
}

WingSection section(double x, double y, double z, double chord, const std::string& airfoil) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = airfoil;
    return s;
}
ControlSurface control(const std::string& name, double hinge, double gs, double ga, double lim) {
    ControlSurface c;
    c.name = name;
    c.hingeChordFrac = hinge;
    c.minDeg = -lim;
    c.maxDeg = lim;
    c.gainSym = gs;
    c.gainAnti = ga;
    return c;
}
Rotor prop(const std::string& id, const Vec3& hub, int spin, double D, double pitch) {
    Rotor p;
    p.id = id;
    p.role = RotorRole::Cruise;
    p.hub = hub;
    p.thrustAxisCruise = {-1, 0, 0};
    p.tiltPivot = hub;
    p.tiltMinDeg = p.tiltMaxDeg = 0;
    p.diameter = D;
    p.pitchInch = pitch;
    p.spin = spin;
    p.motorId = "m";
    return p;
}

// Обычный самолёт: крыло λ 8 (b 2 м, c 0,25 м), ГО, киль с рулём направления, элероны. pushers: 1 — толкающий
// винт на оси; 2 — два тянущих винта на крыле (y ±0,45 м).
Aircraft plane(int motors) {
    Aircraft ac;
    ac.name = motors == 1 ? "однодвигательный самолёт (тест OEI)" : "двухмоторный самолёт (тест OEI)";
    ac.refArea = 0.5;
    ac.refChord = 0.25;
    ac.refSpan = 2.0;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.5, 0, 0, 0.25, "NACA 2412"), section(0.5, 1.0, 0, 0.25, "NACA 2412")};
    ControlSurface ail = control("aileron", 0.75, 0, 1, 20);
    ail.etaStart = 0.6;
    w.controls.push_back(ail);
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(1.25, 0, 0.05, 0.15, "NACA 0012"), section(1.25, 0.3, 0.05, 0.15, "NACA 0012")};
    h.controls.push_back(control("elevator", 0.7, 1, 0, 25));
    ac.surfaces.push_back(h);
    LiftingSurface v;
    v.id = "fin";
    v.role = SurfaceRole::VerticalTail;
    v.mirrorY = false;
    v.sections = {section(1.2, 0, 0.05, 0.2, "NACA 0012"), section(1.25, 0, 0.35, 0.14, "NACA 0012")};
    v.controls.push_back(control("rudder", 0.65, 1, 0, 25));
    ac.surfaces.push_back(v);
    if (motors == 1) ac.rotors.push_back(prop("pusher", {1.05, 0, 0}, 1, 0.28, 7));
    else {
        ac.rotors.push_back(prop("left", {0.35, -0.45, 0}, 1, 0.23, 6));
        ac.rotors.push_back(prop("right", {0.35, 0.45, 0}, -1, 0.23, 6));
    }
    Motor m;
    m.id = "m";
    m.kv = 900;
    ac.motors.push_back(m);
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    b.minVoltage = 13.2;
    ac.batteries.push_back(b);
    ac.masses.push_back(T::pointMass("всё", 3.0, {0.53, 0, 0}));
    ac.refPoint = {0.53, 0, 0};
    return ac;
}

// шестироторный в плоскости (вторая схема для решателя), роторы 10″ на радиусе 0,275 м
Aircraft hexa(const std::string& spins) {
    Aircraft ac;
    ac.name = "шестироторный " + spins + " (тест)";
    for (int i = 0; i < 6; ++i) {
        const double phi = 2 * kPi * i / 6;
        Rotor r;
        r.id = "r" + std::to_string(i + 1);
        r.role = RotorRole::Lift;
        // φ от носа (−x) к правому борту (+y)
        r.hub = {-0.275 * std::cos(phi), 0.275 * std::sin(phi), 0.03};
        r.thrustAxisCruise = {0, 0, 1};
        r.tiltPivot = r.hub;
        r.tiltMinDeg = r.tiltMaxDeg = 0;
        r.diameter = 0.254;
        r.pitchInch = 4.5;
        r.spin = spins[i] == 'P' ? 1 : -1;
        r.motorId = "m";
        ac.rotors.push_back(r);
    }
    Motor m;
    m.id = "m";
    m.kv = 920;
    ac.motors.push_back(m);
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    ac.batteries.push_back(b);
    ac.masses.push_back(T::pointMass("всё", 2.0, {0, 0, 0}));
    ac.refPoint = {0, 0, 0};
    return ac;
}
}  // namespace

int main() {
    try {
        VT_SECTION("ACAI: прямоугольник 0…1 × 0…1");
        {
            Matrix B(2, 2);
            B(0, 0) = 1;
            B(1, 1) = 1;
            T::near("G (0,5; 0,5): ρ = 0,5", acai(B, {0, 0}, {1, 1}, {0.5, 0.5}), 0.5, 1e-12);
            T::near("G (0,2; 0,5): ρ = 0,2", acai(B, {0, 0}, {1, 1}, {0.2, 0.5}), 0.2, 1e-12);
            T::near("G (1,2; 0,5): ρ = −0,2 (снаружи)", acai(B, {0, 0}, {1, 1}, {1.2, 0.5}), -0.2, 1e-12);
            Matrix B1(2, 1);
            B1(0, 0) = 1;
            int rk = 0;
            T::near("ранг 1 < 2: ρ = 0", acai(B1, {0}, {1}, {0.5, 0}, &rk), 0, 0);
            T::near("ранг", rk, 1, 0);
        }

        VT_SECTION("ACAI против опорной функции зонотопа (независимый алгоритм)");
        const double mg = 1.535 * 9.8;  // Du et al.: m 1,535 кг, g 9,8
        {
            const Multi q = multirotor(4, 0.275, 6.125, 0.1, "PNPN", mg, -1, true);
            const double r = acai(q.B, q.lo, q.hi, q.G), s = supportMin(q.B, q.lo, q.hi, q.G);
            std::printf("     квадро без отказа: ρ %.6f, опорная функция %.6f\n", r, s);
            T::truth("квадро без отказа: ρ > 0", r > 0);
            T::rel("квадро без отказа: ρ = min опорной функции", r, s, 0.01);
            const Multi h = multirotor(6, 0.275, 6.125, 0.1, "PPNNPN", mg, -1, true);
            const double rh = acai(h.B, h.lo, h.hi, h.G), sh = supportMin(h.B, h.lo, h.hi, h.G);
            std::printf("     PPNNPN без отказа: ρ %.6f, опорная функция %.6f\n", rh, sh);
            T::rel("PPNNPN без отказа: ρ = min опорной функции", rh, sh, 0.01);
            const Multi h1 = multirotor(6, 0.275, 6.125, 0.1, "PPNNPN", mg, 0, true);
            const double r1 = acai(h1.B, h1.lo, h1.hi, h1.G), s1 = supportMin(h1.B, h1.lo, h1.hi, h1.G);
            std::printf("     PPNNPN отказ 1: ρ %.6f, опорная функция %.6f\n", r1, s1);
            T::near("PPNNPN отказ 1: ρ = min опорной функции (знак и величина)", r1, s1, 0.01 * std::abs(s1) + 1e-4);
        }

        VT_SECTION("ACAI шестироторных: числа Du et al. 2015 (табл.) и независимый расчёт проверяющего");
        {
            // эталон: минимум опорной функции, Nelder–Mead по сфере из 400 стартов (Python, без кода PR;
            // /mnt/project-files/review/oei/), совпадает с Du et al. 2015 (PNPNPN 1,4861; PPNNPN 1,1295…)
            const double refP[7] = {1.12947, 0.72209, 0.45099, 0.45099, 0.72209, -0.21326, -0.21326};
            const double refN[7] = {1.48605, 0, 0, 0, 0, 0, 0};
            for (int f = -1; f < 6; ++f) {
                const std::string tag = f < 0 ? "без отказа" : "отказ " + std::to_string(f + 1);
                const Multi a = multirotor(6, 0.275, 6.125, 0.1, "PPNNPN", mg, f, true);
                T::near("PPNNPN " + tag + ": ρ, Н", acai(a.B, a.lo, a.hi, a.G), refP[f + 1], 1e-4);
                const Multi b = multirotor(6, 0.275, 6.125, 0.1, "PNPNPN", mg, f, true);
                T::near("PNPNPN " + tag + ": ρ, Н", acai(b.B, b.lo, b.hi, b.G), refN[f + 1], 1e-4);
            }
        }

        VT_SECTION("Квадрокоптер и PNPNPN (Du et al. 2015)");
        {
            for (int f = 0; f < 4; ++f) {
                const Multi q = multirotor(4, 0.275, 6.125, 0.1, "PNPN", mg, f, true);
                T::truth("квадро, отказ " + std::to_string(f + 1) + ": ρ ≤ 0", acai(q.B, q.lo, q.hi, q.G) <= 0);
            }
            for (int f = 0; f < 6; ++f) {
                const Multi h = multirotor(6, 0.275, 6.125, 0.1, "PNPNPN", mg, f, true);
                T::near("PNPNPN, отказ " + std::to_string(f + 1) + ": ρ = 0 (на границе, неуправляем)", acai(h.B, h.lo, h.hi, h.G), 0,
                        1e-9);
            }
            const Multi n0 = multirotor(6, 0.275, 6.125, 0.1, "PNPNPN", mg, -1, true);
            T::truth("PNPNPN без отказа: ρ > 0", acai(n0.B, n0.lo, n0.hi, n0.G) > 0);
            // 3D без рыскания: порог K = mg/4
            const Multi lo3 = multirotor(6, 0.275, 0.24 * mg, 0.1, "PNPNPN", mg, 0, false);
            const Multi hi3 = multirotor(6, 0.275, 0.26 * mg, 0.1, "PNPNPN", mg, 0, false);
            T::truth("3D, отказ 1, K = 0,24 mg < mg/4: ρ < 0", acai(lo3.B, lo3.lo, lo3.hi, lo3.G) < 0);
            T::truth("3D, отказ 1, K = 0,26 mg > mg/4: ρ > 0", acai(hi3.B, hi3.lo, hi3.hi, hi3.G) > 0);
            // ровно на пороге — на границе
            const Multi at3 = multirotor(6, 0.275, 0.25 * mg, 0.1, "PNPNPN", mg, 0, false);
            T::near("3D, отказ 1, K = mg/4: ρ = 0", acai(at3.B, at3.lo, at3.hi, at3.G), 0, 1e-9);
        }

        VT_SECTION("Решатель oei: квадрокоптер X (вторая схема)");
        {
            const Aircraft ac = T::quadX();
            FlightCondition fc;
            fc.label = "висение";
            const PointResult pr = T::run("oei", ac, fc, {});
            T::truth("статус Ok", pr.status == Status::Ok);
            T::truth("без отказа ACAI > 0", T::scalar(pr, "oei_acai_nominal") > 0);
            T::truth("балансировка без отказа выполнима", T::scalar(pr, "oei_nominal_trim_feasible") == 1);
            int crit = 0;
            for (const auto& f : pr.findings)
                if (f.code == "oei_uncontrollable" && f.severity == DesignFinding::Severity::Critical) ++crit;
            for (const auto& r : ac.rotors) {
                T::truth("отказ " + r.id + ": ACAI ≤ 0", T::scalar(pr, "oei_acai_" + r.id) <= 0);
                T::truth("отказ " + r.id + ": балансировка тоже невыполнима", T::scalar(pr, "oei_trim_feasible_" + r.id) == 0);
            }
            T::near("Critical oei_uncontrollable на каждый ротор", crit, 4, 0);
            // ACAI решателя = acai() по тем же столбцам, вручную: T_max из решателя, kμ из решателя
            const double W = 1.5 * g0, arm = T::scalar(pr, "oei_arm_m");
            Matrix B(4, 4);
            std::vector<double> lo(4, 0.0), hi(4);
            for (std::size_t j = 0; j < 4; ++j) {
                const Rotor& r = ac.rotors[j];
                const double kmu = T::scalar(pr, "oei_kmu_" + r.id + "_m");
                B(0, j) = 1 / W;
                B(1, j) = r.hub.y / (W * arm);
                B(2, j) = -r.hub.x / (W * arm);
                B(3, j) = (r.spin > 0 ? 1 : -1) * kmu / (W * arm);
                hi[j] = T::scalar(pr, "oei_Tmax_" + r.id + "_N");
            }
            T::rel("ACAI без отказа = acai() по столбцам, собранным вручную", T::scalar(pr, "oei_acai_nominal"),
                   acai(B, lo, hi, {1, 0, 0, 0}), 1e-9);
        }

        VT_SECTION("Решатель oei: шестироторные PNPNPN и PPNNPN");
        {
            for (const std::string sp : {"PNPNPN", "PPNNPN"}) {
                const Aircraft ac = hexa(sp);
                FlightCondition fc;
                fc.label = "висение";
                const PointResult pr = T::run("oei", ac, fc, {{"trimCheck", "0"}});
                T::truth(sp + ": статус Ok", pr.status == Status::Ok);
                int ok = 0;
                for (const auto& r : ac.rotors) ok += T::scalar(pr, "oei_controllable_" + r.id) == 1;
                std::printf("     %s: ACAI без отказа %.4f, управляем при отказе %d из 6:", sp.c_str(),
                            T::scalar(pr, "oei_acai_nominal"), ok);
                for (const auto& r : ac.rotors) std::printf(" %s %.4f", r.id.c_str(), T::scalar(pr, "oei_acai_" + r.id));
                std::printf("\n");
                if (sp == "PNPNPN") T::near("PNPNPN: управляем при отказе (Du et al.: ни одного)", ok, 0, 0);
                else T::truth("PPNNPN: управляем хотя бы при одном отказе (Du et al.)", ok > 0);
            }
        }

        VT_SECTION("Решатель oei: tilt-tri ред. 7.4, висение");
        {
            const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            FlightCondition fc;
            fc.label = "висение";
            for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = 90;
            const PointResult pr = T::run("oei", ac, fc, {});
            T::truth("статус Ok", pr.status == Status::Ok);
            std::printf("     ACAI без отказа %.4f; отказ:", T::scalar(pr, "oei_acai_nominal"));
            for (const auto& r : ac.rotors) std::printf(" %s %.4f (баланс %g)", r.id.c_str(), T::scalar(pr, "oei_acai_" + r.id),
                                                        T::scalar(pr, "oei_trim_feasible_" + r.id));
            std::printf("\n     T_max:");
            for (const auto& r : ac.rotors) std::printf(" %s %.1f Н", r.id.c_str(), T::scalar(pr, "oei_Tmax_" + r.id + "_N"));
            std::printf("\n");
            T::truth("без отказа ACAI > 0", T::scalar(pr, "oei_acai_nominal") > 0);
            // три ротора: без любого из них нет момента по одной из осей (крен или тангаж)
            for (const auto& r : ac.rotors) T::truth("отказ " + r.id + ": неуправляем (ACAI ≤ 0)", T::scalar(pr, "oei_acai_" + r.id) <= 0);
            // ход векторного управления из .param пользователя: Q_TILT_TYPE 2, Q_TILT_YAW_ANGLE 8
            const PointResult pp = T::run("oei", ac, fc, {{"paramFile", T::dataDir() + "/params/VTOL_rev7_ArduPilot.param"}, {"trimCheck", "0"}});
            T::near("paramFile: ход наклона = Q_TILT_YAW_ANGLE, °", T::scalar(pp, "oei_tilt_authority_deg"), 8, 0);
            T::truth("с ходом 8° вывод тот же: без отказа ACAI > 0", T::scalar(pp, "oei_acai_nominal") > 0);
            for (const auto& r : ac.rotors) T::truth("ход 8°, отказ " + r.id + ": ACAI ≤ 0", T::scalar(pp, "oei_acai_" + r.id) <= 0);
            const PointResult p0 = T::run("oei", ac, fc, {{"params", "Q_TILT_TYPE=0"}, {"trimCheck", "0"}});
            T::near("Q_TILT_TYPE 0: векторного управления нет, °", T::scalar(p0, "oei_tilt_authority_deg"), 0, 0);
        }

        VT_SECTION("Решатель oei: полёт вперёд");
        {
            // однодвигательный: без мотора — планирование, tan γ = −D/L в той же точке
            const Aircraft ac = plane(1);
            FlightCondition fc;
            fc.label = "крейсер 18 м/с";
            fc.airspeed = 18;
            const PointResult pr = T::run("oei", ac, fc, {});
            T::truth("статус Ok", pr.status == Status::Ok);
            T::truth("без мотора горизонтальный полёт невозможен", T::scalar(pr, "oei_level_feasible_pusher") == 0);
            T::truth("но планирование есть", T::scalar(pr, "oei_controllable_pusher") == 1);
            T::truth("замечание oei_no_level_flight", T::hasFinding(pr, "oei_no_level_flight"));
            const double gamma = T::scalar(pr, "oei_gamma_deg_pusher"), alpha = T::scalar(pr, "oei_alpha_deg_pusher");
            FlightCondition f = fc;
            f.alphaDeg = alpha;
            f.rotors["pusher"].enabled = false;
            for (const auto& [k, v] : pr.scalars)
                if (k.rfind("oei_pusher_", 0) == 0 && k.size() > 15) f.controlsDeg[k.substr(11, k.size() - 15)] = v;
            EvalOptions eo = evalOptionsFrom({{"nSpanWing", "12"}, {"nSpanOther", "6"}, {"nChord", "3"}, {"nPsi", "8"}}, "trim");
            eo.rotors = true;
            const AircraftEval e = evaluateAircraft(ac, f, eo);
            // подъёмная и лобовая в осях потока: e_D = направление потока (cos α, 0, sin α), e_L ⟂ вверх
            const double a = deg2rad(alpha);
            const Vec3 eD{std::cos(a), 0, std::sin(a)}, eL{-std::sin(a), 0, std::cos(a)};
            const double D = e.aero.force.dot(eD), L = e.aero.force.dot(eL);
            std::printf("     γ %.3f°, α %.3f°, L/D %.2f\n", gamma, alpha, L / D);
            // γ — неизвестная балансировки (допуск по Fx 0,2 % веса ≈ 0,1° угла)
            T::near("γ планирования = −atan(D/L), град", gamma, -rad2deg(std::atan(D / L)), 0.02);

            const Aircraft tw = plane(2);
            const PointResult p2 = T::run("oei", tw, fc, {});
            T::truth("двухмоторный: статус Ok", p2.status == Status::Ok);
            for (const char* id : {"left", "right"}) {
                const std::string s = id;
                T::truth("двухмоторный, отказ " + s + ": горизонтальный полёт есть", T::scalar(p2, "oei_level_feasible_" + s) == 1);
                std::printf("     отказ %s: руль направления %.2f°, элероны %.2f°, ход рулей %.0f %%\n", id,
                            T::scalar(p2, "oei_" + s + "_rudder_sym_deg"), T::scalar(p2, "oei_" + s + "_aileron_anti_deg"),
                            100 * T::scalar(p2, "oei_control_usage_" + s));
            }
            // симметрия: руль направления при отказе левого = −при отказе правого (направления вращения зеркальны)
            T::near("руль направления: отказ левого = −отказ правого, град", T::scalar(p2, "oei_left_rudder_sym_deg"),
                    -T::scalar(p2, "oei_right_rudder_sym_deg"), 0.1);
            T::truth("при отказе левого руль направления парирует (знак ≠ 0)", std::abs(T::scalar(p2, "oei_left_rudder_sym_deg")) > 0.3);
        }
        VT_SECTION("Решатель oei: tilt-tri ред. 7.4, крейсер 20 м/с");
        {
            const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
            FlightCondition fc;
            fc.label = "крейсер 20 м/с";
            fc.airspeed = 20;
            const PointResult pr = T::run("oei", ac, fc, {});
            T::truth("статус Ok", pr.status == Status::Ok);
            for (const auto& r : ac.rotors) {
                T::truth("отказ " + r.id + ": горизонтальный полёт есть", T::scalar(pr, "oei_level_feasible_" + r.id) == 1);
                std::printf("     отказ %s: P %.0f Вт, крен %.2f°, ход рулей %.0f %%, ток до %.1f А\n", r.id.c_str(),
                            T::scalar(pr, "oei_power_W_" + r.id), T::scalar(pr, "oei_bank_deg_" + r.id),
                            100 * T::scalar(pr, "oei_control_usage_" + r.id), T::scalar(pr, "oei_current_max_A_" + r.id));
            }
            // без переднего: второй передний на холостой (иначе нужна отрицательная тяга), летит один задний
            T::truth("отказ front_l: front_r остановлен", T::scalar(pr, "oei_idle_front_l_front_r") == 1);
            // та же точка балансировкой trim с одним задним винтом (rotorSet rear) — та же мощность
            const PointResult rearOnly = T::run("trim", ac, fc, {{"full6", "1"}, {"rotorSet", "rear"}, {"nSpanWing", "12"},
                                                                 {"nSpanOther", "6"}, {"nChord", "3"}, {"nPsi", "8"}});
            T::rel("отказ front_l: P = P балансировки trim только с задним винтом", T::scalar(pr, "oei_power_W_front_l"),
                   T::scalar(rearOnly, "power_electric_W"), 0.02);
        }
    } catch (const std::exception& ex) {
        std::printf("FAIL | исключение: %s\n", ex.what());
        return 1;
    }
    return T::finish("test_oei");
}
