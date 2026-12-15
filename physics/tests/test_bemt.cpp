// Винт (BEMT) против импульсной теории, условий симметрии и стендовых данных.
//  1) Висение: P ≥ P_идеальной (FM < 1), FM в диапазоне реальных винтов, средняя индуктивная скорость.
//  2) Осевой подъём: индуктивная скорость по импульсной теории.
//  3) Направление вращения (контракт: spin = +1 — вращение вокруг −n): зеркальность Y, Mx; реактивный момент.
//  4) Косой обдув: H-сила по потоку, асимметрия.
//  5) Пропеллер в осевом потоке: T(J) убывает, нулевая тяга около геометрического шага, КПД < 1.
//  6) Стенд Hobbywing V6215 + MV 22.1×7.4 при 46 В — это данные калибровки (не независимый эталон):
//     проверка, что калибровка не «уплыла» после изменений поляр.
#include "support/check.hpp"
#include "vtol/physics/bemt.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
Rotor prop22() {
    Rotor r;
    r.id = "p";
    r.diameter = 0.5613;
    r.blades = 2;
    r.pitchInch = 7.4;
    r.hub = {0, 0, 0};
    r.tiltPivot = {0, 0, 0};
    r.thrustAxisCruise = {0, 0, 1};  // ось вверх
    r.tiltMinDeg = r.tiltMaxDeg = 0;
    return r;
}
}  // namespace

int main() {
    const Rotor rot = prop22();
    const BladeGeom b = makeBlade(rot);
    BemtOptions o;
    const double A = kPi * b.R * b.R, rho = o.rho;

    VT_SECTION("Висение: импульсная теория");
    for (double rpm : {3000.0, 5000.0, 7000.0}) {
        BemtResult h = solveBemt(b, rpm * kPi / 30, {0, 0}, 1, o);
        const double Pid = std::pow(h.T, 1.5) / std::sqrt(2 * rho * A);
        const double vh = std::sqrt(h.T / (2 * rho * A));
        const std::string t = "висение " + std::to_string(static_cast<int>(rpm)) + " об/мин: ";
        T::truth(t + "сошёлся", h.converged);
        T::within(t + "P / P_идеальной ≥ 1", h.P / Pid, 1.0, 2.0);
        T::within(t + "FM (реальные винты 0.6–0.82)", h.FM, 0.6, 0.82);
        T::within(t + "v_i ср. / √(T/2ρA)", h.viMean / vh, 0.95, 1.25);
    }

    VT_SECTION("Осевой подъём: импульсная теория v_i = −Vc/2 + √((Vc/2)² + v_h²)");
    for (double Vc : {2.0, 5.0, 10.0}) {
        BemtResult c = solveBemt(b, 6000 * kPi / 30, {Vc, 0}, 1, o);
        const double vh2 = c.T / (2 * rho * A);
        const double viM = -Vc / 2 + std::sqrt(Vc * Vc / 4 + vh2);
        T::rel("подъём " + std::to_string(static_cast<int>(Vc)) + " м/с: v_i ср. / импульсная теория", c.viMean, viM * 1.08,
               0.12);
    }

    VT_SECTION("Направление вращения");
    {
        // косой обдув: воздух по +x (аппарат летит в −x), ось винта +z
        const double om0 = 5000 * kPi / 30;
        Rotor rp = rot, rm = rot;
        rp.spin = +1; rm.spin = -1;
        RotorResult p = rotorLoads(rp, b, 0, om0, {12, 0, 1}, {0, 0, 0}, o);
        RotorResult m = rotorLoads(rm, b, 0, om0, {12, 0, 1}, {0, 0, 0}, o);
        T::rel("spin ±1: тяга одинакова", m.thrust, p.thrust, 1e-9);
        T::rel("spin ±1: момент одинаков", m.torque, p.torque, 1e-9);
        T::near("spin ±1: боковая сила зеркальна (Fy+ + Fy−)", p.hubLoads.force.y + m.hubLoads.force.y, 0,
                1e-9 + 1e-6 * std::abs(p.hubLoads.force.y));
        T::near("spin ±1: момент крена зеркален (Mx+ + Mx−)", p.hubLoads.moment.x + m.hubLoads.moment.x, 0,
                1e-9 + 1e-6 * std::abs(p.hubLoads.moment.x));
        // вращение вокруг +z (spin −1): лопасть на +y идёт навстречу потоку (наступающая) — тяга там больше,
        // момент r × F = (+y) × (+z) направлен по +x
        T::truth("spin −1: наступающая сторона +y, момент по +x", m.hubLoads.moment.x > 0);

        // реактивный момент на планер: spin = +1 — винт вращается вокруг −n, реакция по +n
        Rotor r1 = rot, r2 = rot;
        r1.spin = +1; r2.spin = -1;
        const double om = 5000 * kPi / 30;
        RotorResult a = rotorLoads(r1, b, 0, om, {0, 0, 0}, {0, 0, 0}, o);
        RotorResult c = rotorLoads(r2, b, 0, om, {0, 0, 0}, {0, 0, 0}, o);
        T::truth("spin +1 (вращение вокруг −n): реактивный момент по +n", a.hubLoads.moment.z > 0);
        T::truth("spin −1 (вращение вокруг +n): реактивный момент по −n", c.hubLoads.moment.z < 0);
        T::rel("|реактивный момент| = Q", a.hubLoads.moment.z, a.torque, 1e-9);
        T::rel("тяга по оси n", a.hubLoads.force.z, a.thrust, 1e-9);
    }

    VT_SECTION("Косой обдув (горизонтальный полёт ротора)");
    {
        // аппарат летит вперёд (−x) со скоростью 10 м/с: воздух относительно аппарата идёт по +x
        const double om = 5500 * kPi / 30;
        Rotor r1 = rot;
        RotorResult e = rotorLoads(r1, b, 0, om, {10, 0, 0}, {0, 0, 0}, o);
        RotorResult h = rotorLoads(r1, b, 0, om, {0, 0, 0}, {0, 0, 0}, o);
        T::truth("H-сила направлена по потоку воздуха (+x)", e.hubLoads.force.x > 0);
        T::truth("тяга в косом обдуве при тех же оборотах больше, чем в висении (эффект поступательной скорости)",
                 e.thrust > h.thrust);
    }

    VT_SECTION("Пропеллер в осевом потоке");
    {
        const double om = 6000 * kPi / 30, n = 6000 / 60.0;
        double Tprev = 1e9, J0 = -1, etaMax = 0;
        bool mono = true;
        for (double J = 0.05; J <= 0.6; J += 0.025) {
            BemtResult r = solveBemt(b, om, {J * n * rot.diameter, 0}, 1, o);
            if (r.T > Tprev + 1e-6) mono = false;
            if (J0 < 0 && r.T <= 0) J0 = J;
            if (r.T > 0) etaMax = std::max(etaMax, r.eta);
            Tprev = r.T;
        }
        T::truth("T(J) монотонно убывает", mono);
        // геометрический шаг 7.4/22.1 = 0.335. У винтов с малым P/D нулевая тяга при J ≈ (1.2…1.6)·P/D
        // (вклад α0 профиля). Для этого винта данных обдува нет — риск, см. README: проверить по логам.
        T::within("J нулевой тяги / (P/D)", J0 / (7.4 / 22.1), 1.1, 1.7);
        T::within("макс. КПД пропеллера", etaMax, 0.45, 0.85);
    }

    VT_SECTION("Стенд Hobbywing V6215 + MV 22.1×7.4, 46 В (данные калибровки)");
    {
        // hobbywing.com, HV6215 210KV: об/мин, тяга г, электрическая мощность Вт
        const double rpm[] = {2931, 3981, 4624, 5533, 6301, 7220};
        const double Tg[] = {2117, 3974, 5429, 7858, 10208, 13879};
        const double Pe[] = {227.3, 534, 840.5, 1467.4, 2214.4, 3733.4};
        for (int i = 0; i < 6; ++i) {
            BemtResult s = solveBemt(b, rpm[i] * kPi / 30, {0, 0}, 1, o);
            const std::string t = "стенд " + std::to_string(static_cast<int>(rpm[i])) + " об/мин: ";
            T::rel(t + "тяга, г", s.T / 9.80665 * 1000, Tg[i], 0.05);
            T::rel(t + "эл. мощность (η привода 0.75), Вт", s.P / o.driveEfficiency, Pe[i], 0.15);
        }
    }
    return T::finish("test_bemt");
}
