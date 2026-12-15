// Винт (BEMT) против импульсной теории, условий симметрии и стендовых данных.
//  1) Висение: P ≥ P_идеальной (FM < 1), FM в диапазоне реальных винтов, средняя индуктивная скорость.
//  2) Осевой подъём: индуктивная скорость по импульсной теории.
//  3) Направление вращения (контракт: spin = +1 — вращение вокруг −n): зеркальность Y, Mx; реактивный момент.
//  4) Косой обдув: H-сила по потоку, асимметрия.
//  5) Пропеллер в осевом потоке: T(J) убывает, нулевая тяга около геометрического шага, КПД < 1.
//  6) Стенд Hobbywing V6215 + MV 22.1×7.4 при 46 В — это данные калибровки (не независимый эталон):
//     проверка, что калибровка не «уплыла» после изменений поляр (тяга и измеренный момент на валу).
//  7) UIUC APC 10×4.7 SF — лопасть с известной геометрией, без калибровки: фактическое расхождение
//     (ограничение: профиль APC неизвестен), см. README physics.
#include <fstream>
#include <sstream>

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
// таблица чисел из файла UIUC (строки, начинающиеся с цифры)
std::vector<std::vector<double>> readTable(const std::string& f) {
    std::ifstream in(f);
    std::vector<std::vector<double>> v;
    std::string l;
    while (std::getline(in, l)) {
        if (l.empty() || !(std::isdigit(static_cast<unsigned char>(l[0])) || l[0] == '.' || l[0] == ' ')) continue;
        std::istringstream s(l);
        std::vector<double> r;
        double x;
        while (s >> x) r.push_back(x);
        if (r.size() >= 2) v.push_back(r);
    }
    return v;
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
        const double Qm[] = {0.56, 1.03, 1.41, 2.05, 2.68, 3.68};  // момент на валу, Н·м (тот же лист стенда)
        for (int i = 0; i < 6; ++i) {
            BemtResult s = solveBemt(b, rpm[i] * kPi / 30, {0, 0}, 1, o);
            const std::string t = "стенд " + std::to_string(static_cast<int>(rpm[i])) + " об/мин: ";
            T::rel(t + "тяга, г", s.T / 9.80665 * 1000, Tg[i], 0.035);
            T::rel(t + "момент на валу, Н·м", s.Q, Qm[i], 0.035);
            // FM стенда = T^1,5 / (√(2ρA)·Q·ω): 0,71…0,73
            const double fmStand = std::pow(Tg[i] * 9.80665e-3, 1.5) / (std::sqrt(2 * rho * A) * Qm[i] * rpm[i] * kPi / 30);
            T::near(t + "FM против стенда", s.FM, fmStand, 0.04);
            T::rel(t + "эл. мощность (постоянный η привода 0.8), Вт", s.P / o.driveEfficiency, Pe[i], 0.10);
        }
    }
    VT_SECTION("UIUC APC 10×4.7 SF: известная геометрия лопасти, без калибровки (фактическое расхождение, ограничение)");
    {
        // Brandt & Selig, UIUC Propeller Data Site vol. 1: apcsf_10x4.7_geom (r/R, c/R, β), статика kt0835,
        // J-развёртка rd0840 при 6020 об/мин. Профиль APC не опубликован — это главное неизвестное:
        // NACA 4412 даёт заниженную тягу, E63 (тонкий, сильно изогнутый) — завышенную в полёте.
        // Требование «±10 %» эта сверка НЕ выполняет; полосы ниже фиксируют сегодняшнее поведение, чтобы
        // изменение модели было видно (и обновлено в README), а не прошло молча.
        const std::string d = std::string(VTOL_PHYSICS_REF_DIR) + "/uiuc/";
        auto geomT = readTable(d + "apcsf_10x4.7_geom.txt");
        T::truth("геометрия APC прочитана (18 станций)", geomT.size() == 18);
        std::vector<std::array<double, 2>> e63;
        {
            std::ifstream in(d + "e63.dat");
            std::string l;
            std::getline(in, l);
            double x, y;
            while (in >> x >> y) e63.push_back({x, y});
        }
        T::truth("координаты E63 прочитаны", e63.size() > 50);
        struct Case { const char* name; double ctLo, ctHi, cpLo, cpHi, j0Lo, j0Hi; };
        for (const Case& cs : {Case{"NACA 4412", 0.74, 0.86, 0.58, 0.72, 0.53, 0.61},
                               Case{"E63", 0.90, 1.22, 0.90, 1.30, 0.72, 0.80}}) {
            Rotor r;
            r.diameter = 0.254;
            r.blades = 2;
            for (auto& g : geomT) {
                BladeStation s;
                s.rR = g[0];
                s.chordR = g[1];
                s.twistDeg = g[2];
                s.airfoil = cs.name;
                r.blade.push_back(s);
            }
            BladeGeom bb = makeBlade(r, 30);
            T::near(std::string(cs.name) + ": заданная лопасть без калибровки (cdScale)", bb.cdScale, 1.0, 0);
            if (std::string(cs.name) == "E63")
                for (auto& a : bb.airfoil) a.xy = e63;
            double ctMin = 9, ctMax = 0, cpMin = 9, cpMax = 0;
            for (auto& st : readTable(d + "apcsf_10x4.7_static_kt0835.txt")) {
                const double nrev = st[0] / 60;
                BemtResult s = solveBemt(bb, 2 * kPi * nrev, {0, 0}, 1, o);
                ctMin = std::min(ctMin, s.CT / st[1]); ctMax = std::max(ctMax, s.CT / st[1]);
                cpMin = std::min(cpMin, s.CP / st[2]); cpMax = std::max(cpMax, s.CP / st[2]);
            }
            const std::string t = std::string("APC 10×4.7, профиль ") + cs.name + ": ";
            T::within(t + "статика CT/CT_UIUC, мин", ctMin, cs.ctLo, cs.ctHi);
            T::within(t + "статика CT/CT_UIUC, макс", ctMax, cs.ctLo, cs.ctHi);
            T::within(t + "статика CP/CP_UIUC, мин", cpMin, cs.cpLo, cs.cpHi);
            T::within(t + "статика CP/CP_UIUC, макс", cpMax, cs.cpLo, cs.cpHi);
            // J нулевой тяги при 6020 об/мин (UIUC: 0,65)
            const double nrev = 6020.0 / 60;
            double jPrev = 0, tPrev = 1, j0 = 0;
            for (double J = 0.3; J < 1.0; J += 0.01) {
                BemtResult s = solveBemt(bb, 2 * kPi * nrev, {J * nrev * 0.254, 0}, 1, o);
                if (tPrev > 0 && s.CT <= 0) { j0 = jPrev + (J - jPrev) * tPrev / (tPrev - s.CT); break; }
                jPrev = J; tPrev = s.CT;
            }
            T::within(t + "J нулевой тяги (UIUC 0,65)", j0, cs.j0Lo, cs.j0Hi);
        }
    }

    VT_SECTION("Множитель хорды лопасти (BemtOptions::bladeChordScale)");
    {
        BemtOptions o2 = o;
        o2.bladeChordScale = 1.1;
        const BladeGeom b1 = makeBlade(rot, o, 24), b2 = makeBlade(rot, o2, 24);
        T::near("×1: та же лопасть, что makeBlade(rotor)", b1.chord[5], b.chord[5], 1e-15);
        T::rel("×1.1: хорда ×1.1", b2.chord[5], 1.1 * b1.chord[5], 1e-12);
        T::near("×1.1: калибровка сохраняется (cdScale)", b2.cdScale, b1.cdScale, 0);
        T::near("×1.1: углы установки те же", b2.beta[5], b1.beta[5], 1e-15);
        const double w = 5000 * kPi / 30;
        const double t1 = solveBemt(b1, w, {0, 0}, 1, o).T, t2 = solveBemt(b2, w, {0, 0}, 1, o).T;
        // висение: T ∝ σ^(2/3)…σ при постоянных оборотах — рост 6,6…10 %
        T::within("висение 5000 об/мин: T(×1.1)/T(×1)", t2 / t1, 1.066, 1.10);
        // множитель Cd: профильная мощность растёт пропорционально, тяга почти не меняется
        BemtOptions o3 = o;
        o3.bladeCdScale = 1.2;
        const BladeGeom b3 = makeBlade(rot, o3, 24);
        T::near("bladeCdScale 1.2: cdScale = калибровка × 1.2", b3.cdScale, 1.2 * b1.cdScale, 1e-12);
        const BemtResult r1 = solveBemt(b1, w, {0, 0}, 1, o), r3 = solveBemt(b3, w, {0, 0}, 1, o);
        T::within("bladeCdScale 1.2: P(×1.2)/P(×1) (профильная доля мощности 15–40 %)", r3.P / r1.P, 1.03, 1.08);
        T::within("bladeCdScale 1.2: T почти та же", r3.T / r1.T, 0.97, 1.0);
    }

    return T::finish("test_bemt");
}
