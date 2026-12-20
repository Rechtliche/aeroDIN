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
//  8) Независимая сверка на винтах с ИЗВЕСТНЫМИ геометрией и профилями (ref/flowunsteady): DJI 9443 в висении
//     (Zawodny & Boyd 2016) — проходит; Beaver (TU Delft), CT от угла атаки оси при J 0.9 (Sinnige et al. 2019) —
//     абсолютный CT и форма прироста с углом — ограничения (полосы).
#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "support/check.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/polardb.hpp"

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
// CSV с заголовком (строки, начинающиеся не с числа, пропускаются)
std::vector<std::vector<double>> readCsv(const std::string& f) {
    std::ifstream in(f);
    if (!in) throw std::runtime_error("нет файла " + f);
    std::vector<std::vector<double>> v;
    std::string l;
    while (std::getline(in, l)) {
        if (l.empty() || !(std::isdigit(static_cast<unsigned char>(l[0])) || l[0] == '-' || l[0] == '.')) continue;
        for (char& c : l) if (c == ',') c = ' ';
        std::istringstream s(l);
        std::vector<double> r;
        double x;
        while (s >> x) r.push_back(x);
        if (r.size() >= 2) v.push_back(r);
    }
    return v;
}
double interpCol(const std::vector<std::vector<double>>& t, double x) {
    std::vector<double> xs, ys;
    for (const auto& r : t) { xs.push_back(r[0]); ys.push_back(r[1]); }
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    std::size_t i = 1;
    while (xs[i] < x) ++i;
    return ys[i - 1] + (ys[i] - ys[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
}
// Профиль по файлам FLOWUnsteady: поляра (Re из имени файла) и/или контур
Airfoil fuAirfoil(const std::string& dir, const std::string& polarFile, const std::string& contourFile, bool usePolar) {
    Airfoil a;
    a.name = usePolar ? polarFile : contourFile;
    if (usePolar) {
        MeasuredPolar m;
        const auto p = polarFile.find("Re");
        m.Re = std::stod(polarFile.substr(p + 2));
        m.source = "FLOWUnsteady " + polarFile;
        for (const auto& r : readCsv(dir + polarFile)) m.rows.push_back({r[0], r[1], r[2], r.size() > 3 ? r[3] : 0.0});
        a.polars.push_back(m);
    } else {
        for (const auto& r : readCsv(dir + contourFile)) a.xy.push_back({r[0], r[1]});
    }
    return a;
}
// Лопасть по Rotor::blade (r/R, c/R, β) + профили по ближайшей станции таблицы *_airfoils.csv
struct FuSection { double rR; std::string contour, polar; };
BladeGeom fuBlade(const std::string& dir, const std::string& chordF, const std::string& twistF, double D, int B, double rHubR,
                  const std::vector<FuSection>& secs, bool usePolar) {
    const auto ch = readCsv(dir + chordF), tw = readCsv(dir + twistF);
    Rotor r;
    r.diameter = D;
    r.blades = B;
    const double r0 = std::max({rHubR, ch.front()[0], tw.front()[0]});
    for (int i = 0; i <= 60; ++i) {
        BladeStation s;
        s.rR = r0 + (1 - r0) * i / 60.0;
        s.chordR = interpCol(ch, s.rR);
        s.twistDeg = interpCol(tw, s.rR);
        r.blade.push_back(s);
    }
    BladeGeom b = makeBlade(r, 40);
    for (std::size_t i = 0; i < b.r.size(); ++i) {
        const double x = b.r[i] / b.R;
        std::size_t k = 0;
        for (std::size_t j = 1; j < secs.size(); ++j)
            if (std::abs(secs[j].rR - x) < std::abs(secs[k].rR - x)) k = j;
        b.airfoil[i] = fuAirfoil(dir, secs[k].polar, secs[k].contour, usePolar);
    }
    return b;
}
// Clark Y (ординаты в % хорды, нижняя поверхность плоская от 30 %), толщина 11,7 % — масштаб по y до t/c
Airfoil clarkY(double tc) {
    static const double x[] = {0, 1.25, 2.5, 5, 7.5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100};
    static const double yu[] = {3.50, 5.45, 6.50, 7.90, 8.85, 9.60, 10.69, 11.36, 11.70, 11.40, 10.52, 9.15, 7.35, 5.22, 2.80, 1.49, 0.12};
    static const double yl[] = {3.50, 1.93, 1.47, 0.93, 0.63, 0.42, 0.15, 0.03, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    const double k = tc / 0.117;
    Airfoil a;
    a.name = "Clark Y " + std::to_string(tc);
    for (int i = 16; i >= 0; --i) a.xy.push_back({x[i] / 100, k * (yu[i] - 3.5) / 100});
    for (int i = 1; i <= 16; ++i) a.xy.push_back({x[i] / 100, k * (yl[i] - 3.5) / 100});
    return a;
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

    VT_SECTION("Независимая сверка: винты с известной геометрией и профилями (FLOWUnsteady, MIT)");
    {
        const std::string d = std::string(VTOL_PHYSICS_REF_DIR) + "/flowunsteady/";
        // ---- Beaver (TU Delft), 4 лопасти, D 0.237 м, J 0.9, V 40 м/с, ρ 1.225 ----
        const std::vector<FuSection> bs{{0.0, "beaver-sec1_rfl.csv", "beaver-sec1-ncrit9-Re20000-Ma57.csv"},
                                        {0.1875, "beaver-sec2_rfl.csv", "beaver-sec2-ncrit14-Re62717-Ma0.csv"},
                                        {0.25, "beaver-sec3_rfl.csv", "beaver-sec5-ncrit6-Re146730-Ma0.csv"},
                                        {0.8, "beaver-sec7_rfl.csv", "beaver-sec8-ncrit6-Re141607-Ma0.csv"},
                                        {1.0, "beaver-sec8_rfl.csv", "beaver-sec8-ncrit6-Re141607-Ma0.csv"}};
        const auto exp = readCsv(d + "beaver/exp_CT_vs_incidence_J0.9.csv");
        T::truth("Beaver: эксперимент прочитан (21 точка)", exp.size() == 21);
        BemtOptions ob;
        ob.rho = 1.225; ob.mu = 1.79e-5; ob.a = 342.35;
        ob.nPsi = 36;
        const double D = 0.237, V = 40, J = 0.9, nrev = V / (J * D);
        // При J 0.9 винт слабо нагружен: ±1° угла лопасти меняет CT на ±24 % (проверено ниже). Крутка взята из
        // twistdist без смещения, как в propeller_incidence.jl (pitch = 0), поэтому +23 % по абсолютному CT — это
        // расхождение модели в слабонагруженном режиме (плюс не учтены стреловидность и вынос сечений: sweep/height).
        // Допуск на прирост CT с углом атаки — по разбросу самих данных (оцифровка рис. 10 и эксперимент):
        // СКО остатка гладкой кубической аппроксимации CT/CT₀(α), допуск = 3·СКО (не меньше 1 %).
        double tolTrend = 0.01;
        {
            std::vector<double> x, y;
            for (const auto& e : exp) { x.push_back(e[0]); y.push_back(e[1] / exp[0][1]); }
            // МНК кубика: нормальные уравнения 4×4
            double M[4][5] = {};
            for (std::size_t i = 0; i < x.size(); ++i) {
                double p[4] = {1, x[i], x[i] * x[i], x[i] * x[i] * x[i]};
                for (int a = 0; a < 4; ++a) { for (int c = 0; c < 4; ++c) M[a][c] += p[a] * p[c]; M[a][4] += p[a] * y[i]; }
            }
            for (int a = 0; a < 4; ++a)
                for (int r2 = a + 1; r2 < 4; ++r2) { const double f = M[r2][a] / M[a][a]; for (int c = a; c < 5; ++c) M[r2][c] -= f * M[a][c]; }
            double k[4];
            for (int a = 3; a >= 0; --a) { double t = M[a][4]; for (int c = a + 1; c < 4; ++c) t -= M[a][c] * k[c]; k[a] = t / M[a][a]; }
            double ss = 0;
            for (std::size_t i = 0; i < x.size(); ++i) {
                const double f = k[0] + k[1] * x[i] + k[2] * x[i] * x[i] + k[3] * x[i] * x[i] * x[i];
                ss += std::pow(y[i] / f - 1, 2);
            }
            const double rms = std::sqrt(ss / static_cast<double>(x.size() - 4));
            tolTrend = std::max(0.01, 3 * rms);
            std::printf("   Beaver: разброс данных CT/CT₀ относительно кубической аппроксимации: СКО %.2f %% → допуск %.1f %%\n", 100 * rms,
                        100 * tolTrend);
        }
        for (bool usePolar : {true, false}) {
            const BladeGeom bb = fuBlade(d + "beaver/", "beaver_chorddist.csv", "beaver_twistdist.csv", D, 4, 0.0175 / 0.1185, bs, usePolar);
            T::near("Beaver: заданная лопасть без калибровки (cdScale)", bb.cdScale, 1.0, 0);
            const std::string t = std::string("Beaver, ") + (usePolar ? "поляры XFOIL" : "airfoil2d по контурам") + ": ";
            std::vector<double> ct;
            for (const auto& e : exp) {
                const double a = deg2rad(e[0]);
                ct.push_back(solveBemt(bb, 2 * kPi * nrev, {V * std::cos(a), V * std::sin(a)}, 1, ob).CT);
            }
            double worstRatio = 0, worstAbs = 0;
            for (std::size_t i = 0; i < exp.size(); ++i) {
                const double rr = (ct[i] / ct[0]) / (exp[i][1] / exp[0][1]) - 1;
                worstRatio = std::max(worstRatio, std::abs(rr));
                worstAbs = std::max(worstAbs, std::abs(ct[i] / exp[i][1] - 1));
                std::printf("   %sα %5.2f°: CT %.4f, эксп. %.4f (%+.1f %%); CT/CT(0) %.3f, эксп. %.3f (%+.1f %%)\n", t.c_str(), exp[i][0], ct[i],
                            exp[i][1], 100 * (ct[i] / exp[i][1] - 1), ct[i] / ct[0], exp[i][1] / exp[0][1], 100 * rr);
            }
            // форма кривой: у нас прирост ∝ α² сильнее при малых углах занижен (−4 % при 6–9°), при 18–19° завышен (+4 %);
            // это больше разброса данных — ограничение, полоса фиксирует сегодняшнее поведение
            std::printf("   %sприрост CT с углом 0…20°: наибольшее |Δ(CT/CT₀)| %.1f %% при допуске по данным %.1f %%\n", t.c_str(),
                        100 * worstRatio, 100 * tolTrend);
            T::truth(t + "прирост CT с углом: отклонение больше разброса данных — записано ограничением", worstRatio > tolTrend);
            T::within(t + "прирост CT с углом 0…20°: наибольшее |Δ(CT/CT₀)| — ограничение", worstRatio, 0.02, usePolar ? 0.06 : 0.09);
            T::within(t + "CT/CT₀ при 19.8° (эксп. 1.351) — ограничение", ct.back() / ct[0], usePolar ? 1.33 : 1.22, usePolar ? 1.41 : 1.32);
            // абсолютный CT: ограничение, полоса фиксирует сегодняшнее поведение (см. README physics)
            T::within(t + "абсолютный CT/CT_эксп при 0° — ограничение (угол лопасти ±1° = ±25 %)", ct[0] / exp[0][1],
                      usePolar ? 1.15 : 1.25, usePolar ? 1.30 : 1.45);
            std::printf("   %sнаибольшее |ΔCT| %.1f %%\n", t.c_str(), 100 * worstAbs);
            if (usePolar) {
                double dct[2];
                int k = 0;
                for (double db : {-1.0, 1.0}) {
                    BladeGeom b2 = bb;
                    for (auto& x : b2.beta) x += deg2rad(db);
                    dct[k++] = solveBemt(b2, 2 * kPi * nrev, {V, 0}, 1, ob).CT;
                }
                const double sens = (dct[1] - dct[0]) / 2 / solveBemt(bb, 2 * kPi * nrev, {V, 0}, 1, ob).CT;
                std::printf("   Beaver: dCT/dβ = %.1f %% на 1°; CT при β −1°: %.4f (%+.1f %% к эксп.)\n", 100 * sens, dct[0],
                            100 * (dct[0] / exp[0][1] - 1));
                T::within("Beaver: чувствительность CT к углу лопасти при J 0.9, % на 1°", 100 * sens, 15, 35);
            }
        }
        // ---- DJI 9443, 2 лопасти, D 0.24 м, висение 5400 об/мин ----
        const std::vector<FuSection> ds{{0.0, "DJI9443-airfoilsec6.csv", "dji9443-sec1-Re3317-smooth00.csv"},
                                        {0.0857143, "DJI9443-airfoilsec6.csv", "dji9443-sec2-Re13131-smooth00.csv"},
                                        {0.185714, "DJI9443-airfoilsec4.csv", "dji9443-sec3-Re28404-smooth00.csv"},
                                        {0.371429, "DJI9443-airfoilsec3.csv", "dji9443-sec4-Re41039-smooth00.csv"},
                                        {0.714286, "DJI9443-airfoilsec2.csv", "dji9443-sec5-Re44913-smooth00.csv"},
                                        {0.942857, "DJI9443-airfoilsec1.csv", "dji9443-sec6-Re42526-smooth01.csv"},
                                        {1.0, "DJI9443-airfoilsec1.csv", "dji9443-sec7-Re22978-smooth01.csv"}};
        BemtOptions oh;
        oh.rho = 1.071778; oh.mu = 1.85508e-5; oh.a = 342.35;
        for (bool usePolar : {true, false}) {
            const BladeGeom bd = fuBlade(d + "dji9443/", "DJI9443_chorddist.csv", "DJI9443_pitchdist.csv", 0.24, 2, 0.00624 / 0.12, ds, usePolar);
            T::near("DJI 9443: заданная лопасть без калибровки (cdScale)", bd.cdScale, 1.0, 0);
            BemtResult h = solveBemt(bd, 5400 * kPi / 30, {0, 0}, 1, oh);
            const std::string t = std::string("DJI 9443, висение 5400 об/мин, ") + (usePolar ? "поляры FLOWUnsteady" : "airfoil2d по контурам") + ": ";
            std::printf("   %sCT %.4f, CP %.5f, FM %.3f\n", t.c_str(), h.CT, h.CP, h.FM);
            if (usePolar)  // профиль известен, поляры при местных Re 3·10³…4.5·10⁴ — сверка проходит
                T::rel(t + "CT против эксперимента 0.072 (σ 2.5 %)", h.CT, 0.072, 0.10);
            else  // airfoil2d при Re < 5·10⁴ — вне проверенного диапазона (XFOIL-сверка от 2·10⁵): ограничение
                T::within(t + "CT/CT_эксп — ограничение airfoil2d при Re < 5·10⁴", h.CT / 0.072, 1.05, 1.25);
            T::within(t + "FM в диапазоне малых винтов", h.FM, 0.5, 0.8);
        }
    }

    VT_SECTION("Независимая сверка: NACA TR-640 (полноразмерный винт 5868-9, Clark Y, 2 лопасти, D 3,048 м)");
    {
        // Hartman & Biermann 1938: лопасть рис. 2, CT(J) рис. 8, η рис. 5 — оцифровка (README в ref/naca640).
        // Профиль Clark Y с толщиной по h/b, угол от плоской нижней поверхности (как в отчёте), без калибровки.
        // Обороты — по таблице отчёта (15° 1200, 25° 1000, 35° 800 об/мин), при больших J — ≈1012/J об/мин.
        const std::string d = std::string(VTOL_PHYSICS_REF_DIR) + "/naca640/";
        const auto bl = readCsv(d + "blade_5868-9.csv");
        const auto ct = readCsv(d + "exp_CT_2blade.csv"), et = readCsv(d + "exp_eta_2blade.csv");
        const auto em = readCsv(d + "exp_etamax_2blade.csv");
        const double D = 3.048;
        const std::map<int, double> rpm0{{15, 1200}, {20, 1200}, {25, 1000}, {30, 1000}, {35, 800}, {40, 900}, {45, 800}};
        BemtOptions o6;
        o6.rho = 1.225;
        std::vector<std::vector<double>> tc;
        for (const auto& row : bl) tc.push_back({row[0], row[2]});
        auto blade = [&](double b75, double hubRR = 0) {
            Rotor r;
            r.diameter = D;
            r.blades = 2;
            for (const auto& row : bl) {
                BladeStation s;
                s.rR = row[0];
                s.chordR = 2 * row[1];
                s.twistDeg = row[3] + (b75 - 25);
                if (s.rR < hubRR - 1e-9) continue;
                if (r.blade.empty() && s.rR > hubRR + 1e-9 && hubRR > 0 && &row != &bl.front()) {  // станция на границе гондолы (линейно)
                    const auto& p0 = bl[&row - &bl[0] - 1];
                    const double t = (hubRR - p0[0]) / (row[0] - p0[0]);
                    BladeStation h;
                    h.rR = hubRR;
                    h.chordR = 2 * (p0[1] + t * (row[1] - p0[1]));
                    h.twistDeg = p0[3] + t * (row[3] - p0[3]) + (b75 - 25);
                    r.blade.push_back(h);
                }
                r.blade.push_back(s);
            }
            BladeGeom bg = makeBlade(r, 40);
            for (std::size_t i = 0; i < bg.r.size(); ++i) bg.airfoil[i] = clarkY(std::min(0.30, interpCol(tc, bg.r[i] / bg.R)));
            return bg;
        };
        auto at = [&](const BladeGeom& bg, int b75, double J) {
            const double n = std::min(rpm0.at(b75), 1012.0 / std::max(J, 1e-3)) / 60;
            return solveBemt(bg, 2 * kPi * n, {J * n * D, 0}, 1, o6);
        };
        {
            double cl0, cd0, cm0, clm, cdm, cmm;
            PolarDB::instance().eval(clarkY(0.117), 2e6, 0.0, 0.0, cl0, cd0, cm0);
            PolarDB::instance().eval(clarkY(0.117), 2e6, 0.0, -4 * kPi / 180, clm, cdm, cmm);
            std::printf("   airfoil2d Clark Y 11,7 %%, Re 2e6: cl(0°) %.3f, cl(−4°) %.3f (от плоской стороны)\n", cl0, clm);
        }
        const std::map<int, double> j0exp{{15, 0.815}, {25, 1.30}, {35, 1.83}};
        double rMin = 9, rMax = 0;
        for (int b75 : {15, 25, 35}) {
            const BladeGeom bg = blade(b75);
            double lo = 9, hi = 0;
            for (const auto& e : ct) {
                if (static_cast<int>(e[0]) != b75 || e[2] < 0.02) continue;
                const double q = at(bg, b75, e[1]).CT / e[2];
                lo = std::min(lo, q); hi = std::max(hi, q);
            }
            // J нулевой тяги
            double ja = j0exp.at(b75) * 0.8, jb = j0exp.at(b75) * 1.3;
            for (int it = 0; it < 50; ++it) {
                const double jm = 0.5 * (ja + jb);
                (at(bg, b75, jm).CT > 0 ? ja : jb) = jm;
            }
            std::printf("   β%d: CT BEMT/эксп %.3f…%.3f (CT ≥ 0,02); J нулевой тяги %.3f против %.3f\n", b75, lo, hi, ja, j0exp.at(b75));
            // нулевая тяга — от угла нулевой подъёмной силы сечений и геометрии; оцифровка J ±0,01
            T::within("TR-640 β" + std::to_string(b75) + ": J нулевой тяги BEMT/эксп (сдвиг +0,7…+4 % растёт с β — ограничение)",
                      ja / j0exp.at(b75), 0.99, 1.05);
            rMin = std::min(rMin, lo); rMax = std::max(rMax, hi);
        }
        // Ограничение (как абсолютный CT Beaver +23 %): CT завышен на 23–62 % (больше — у нулевой тяги). Профиль airfoil2d
        // Clark Y даёт cl(0°) 0,68 и α0 −5,6° от плоской стороны; поляра Clark Y из опыта не подключена —
        // разделить вклад профиля, эффективной тяги (T − ΔD мотогондолы) и комля в гондоле нельзя.
        std::printf("   CT BEMT/эксп по всем: %.3f…%.3f\n", rMin, rMax);
        T::within("TR-640: CT BEMT/эксп — ограничение airfoil2d Clark Y, нижняя граница", rMin, 1.15, 1.30);
        T::within("TR-640: CT BEMT/эксп — ограничение, верхняя граница (у нулевой тяги, CT 0,02–0,03)", rMax, 1.45, 1.75);
        // КПД при J 0,45 и 0,55, все 7 установок. Без срыва — J ≥ 0,5·J(η max); ниже лопасти в опыте сорваны
        // (CP почти не растёт), BEMT срыв не воспроизводит.
        std::map<int, double> jEtaMax;
        for (const auto& e : em) jEtaMax[static_cast<int>(e[0])] = e[1];
        double dEmin = 9, dEmax = -9, dSmin = 9, dSmax = -9;
        for (const auto& e : et) {
            const int b75 = static_cast<int>(e[0]);
            const double de = at(blade(b75), b75, e[1]).eta - e[2];
            const bool attached = e[1] >= 0.5 * jEtaMax.at(b75);
            std::printf("   β%d J %.2f: η BEMT %.3f против %.3f%s\n", b75, e[1], e[2] + de, e[2], attached ? "" : " (срыв в опыте)");
            if (attached) { dEmin = std::min(dEmin, de); dEmax = std::max(dEmax, de); }
            else { dSmin = std::min(dSmin, de); dSmax = std::max(dSmax, de); }
        }
        // максимум КПД
        double dMmin = 9, dMmax = -9;
        for (const auto& e : em) {
            const int b75 = static_cast<int>(e[0]);
            const BladeGeom bg = blade(b75);
            double best = 0;
            for (double J = 0.6 * e[1]; J < 1.3 * e[1]; J += 0.01) best = std::max(best, at(bg, b75, J).eta);
            const double de = best - e[2];
            std::printf("   β%d: η max BEMT %.3f против %.3f (%+.3f)\n", b75, best, e[2], de);
            dMmin = std::min(dMmin, de); dMmax = std::max(dMmax, de);
        }
        {   // для сравнения: та же лопасть с калибровкой сгенерированной лопасти по Cd (×2, стенд Hobbywing)
            BladeGeom bg = blade(25);
            bg.cdScale = 2;
            double best = 0, ctr = 0;
            for (double J = 0.6; J < 1.3; J += 0.01) best = std::max(best, at(bg, 25, J).eta);
            for (const auto& e : ct)
                if (static_cast<int>(e[0]) == 25 && std::abs(e[1] - 0.750) < 1e-6) ctr = at(bg, 25, e[1]).CT / e[2];
            std::printf("   с Cd×2: β25 η max %.3f (опыт 0.865), CT/эксп при J 0,75 %.3f\n", best, ctr);
        }
        std::printf("   Δη без срыва %+.3f…%+.3f; в срыве %+.3f…%+.3f; Δη max %+.3f…%+.3f\n", dEmin, dEmax, dSmin, dSmax, dMmin, dMmax);
        {   // Опыт — установленный винт: гондола 43×38 дюймов (радиус ≈ 20,2″ = 0,337 R) закрывает комель, CT по эффективной
            // тяге T − ΔD. Вариант без комля внутри гондолы; ΔD не считается — по оценке 1,5…3 % тяги
            // (CdA гондолы со стойками ≈ 0,21 м² по 59 фунтам при 100 миль/ч, ΔD/T ≈ CdA·k/(2A(1+a)), k = 1…2).
            // Разложение с независимой полярой (NeuralFoil) — review/tr640_decomposition в общей папке проекта.
            const double hubRR = std::sqrt(43.0 * 38.0) / 2 / 60.0;
            double lo = 9, hi = 0, eLo = 9, eHi = -9;
            for (int b75 : {15, 25, 35}) {
                const BladeGeom bg = blade(b75, hubRR);
                for (const auto& e : ct)
                    if (static_cast<int>(e[0]) == b75 && e[2] >= 0.02) {
                        const double q = at(bg, b75, e[1]).CT / e[2];
                        lo = std::min(lo, q); hi = std::max(hi, q);
                    }
            }
            for (const auto& e : et) {
                const int b75 = static_cast<int>(e[0]);
                if (e[1] < 0.5 * jEtaMax.at(b75)) continue;
                const double de = at(blade(b75, hubRR), b75, e[1]).eta - e[2];
                eLo = std::min(eLo, de); eHi = std::max(eHi, de);
            }
            std::printf("   установленный винт (комель r/R < %.3f в гондоле): CT BEMT/эксп %.3f…%.3f, Δη без срыва %+.3f…%+.3f; "
                        "с ΔD 1,5…3 %% эффективной тяги — меньше на столько же\n", hubRR, lo, hi, eLo, eHi);
            T::within("TR-640, установленный винт (комель в гондоле): CT BEMT/эксп, нижняя граница", lo, 1.08, 1.20);
            T::within("TR-640, установленный винт: Δη без срыва, верхняя граница", eHi, 0.0, 0.04);
        }
        // Ограничения (полосы измеренного расхождения, как у Beaver): η завышен — мощность крейсера при той же тяге
        // занижена на ~5–8 %; в срыве (взлёт, большой шаг) BEMT завышает η на 0,06–0,21.
        T::within("TR-640: Δη без срыва — ограничение, нижняя", dEmin, 0.0, 0.03);
        T::within("TR-640: Δη без срыва — ограничение, верхняя", dEmax, 0.02, 0.06);
        T::within("TR-640: Δη в срыве (J < 0,5·J(η max)) — срыв не воспроизводится, нижняя", dSmin, 0.03, 0.10);
        T::within("TR-640: Δη в срыве — верхняя", dSmax, 0.15, 0.25);
        T::within("TR-640: Δη max — ограничение, нижняя", dMmin, 0.03, 0.06);
        T::within("TR-640: Δη max — ограничение, верхняя", dMmax, 0.05, 0.09);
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
