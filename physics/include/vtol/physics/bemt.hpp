// vtol/physics/bemt.hpp — винт: теория элемента лопасти + импульсов (BEMT) в общем случае обдува.
//
// Кольцевая теория импульсов Глауэрта для каждого радиуса: dT = 4πρ r F v_i √(V_п² + (V_a + v_i)²) dr,
// v_i(r) — корень (бисекция) равенства импульсной и лопастной тяги, лопастная тяга осредняется по азимуту
// (N_ψ точек) с учётом косой обдувки: окружная скорость Ωr + V_п sin ψ, перекос индуктивной скорости
// по Коулмену k_x = tan(χ/2). Потери на конце и у комля — Прандтль. Закрутка струи — по моменту.
// Висение, осевой полёт, косой обдув (переходный режим, наклонённый винт) — одной формулой.
// Режим кольцевого вихря (снижение) — по эмпирической кривой Лейшмана, помечается предупреждением.
#pragma once
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/results.hpp"

namespace vtol::physics {

struct BladeGeom {
    std::vector<double> r;       // м
    std::vector<double> chord;   // м
    std::vector<double> beta;    // рад, угол установки сечения к плоскости вращения
    std::vector<Airfoil> airfoil;
    double R = 0, Rhub = 0;
    int B = 2;
    double cdScale = 1.0;        // множитель профильного сопротивления (1 — поляра как есть; калибровка — см. makeBlade)
};

// Лопасть из Rotor::blade (без калибровки) или, если её нет, та же лопасть, что строит ядро
// (geom::bladeStations: типичная углепластиковая лопасть, крутка по шагу, NACA 4412) плюс калибровка
// по стенду Hobbywing V6215 + 22.1×7.4, 46 В (тяга и момент на валу, 6 точек 2900…7200 об/мин, ±3,5 %):
// угол установки +kGeneratedBladeTwistCalDeg и профильное сопротивление ×kGeneratedBladeCdScale
// (сумма неучтённых потерь реального винта: шероховатость, толстый комель, неравномерная индуктивная
// скорость; без него момент занижен на 10–14 %, FM завышен до 0,82 против 0,71–0,73 на стенде).
inline constexpr double kGeneratedBladeTwistCalDeg = 0.8;
inline constexpr double kGeneratedBladeCdScale = 2.0;
// Калибровочный винт стенда (22.1×7.4, 2 лопасти): перенос калибровки на винт другого диаметра,
// P/D или числа лопастей не установлен (uncertainty выдаёт Warning при отличии больше 10 %).
inline constexpr double kGeneratedBladeCalDiameterM = 22.1 * 0.0254;
inline constexpr double kGeneratedBladeCalPitchOverD = 7.4 / 22.1;
inline constexpr int kGeneratedBladeCalBlades = 2;
// Лопасть по умолчанию без калибровки — копия geom::bladeStations ядра (совпадение проверяет test_avl).
std::vector<BladeStation> defaultBladeStations(const Rotor& r, int nStations = 25);
BladeGeom makeBlade(const Rotor& rotor, int nStations = 24);

// Скорости набегающего потока в системе диска: V_a — сквозь диск (+ против тяги, как при полёте вперёд),
// V_p — в плоскости диска. Ось x_h — по проекции потока на плоскость диска.
struct DiskInflow {
    double Va = 0, Vp = 0;
};

struct BemtOptions {
    int nPsi = 24;               // точки по азимуту (1 при V_p = 0)
    bool tipLoss = true;
    bool swirl = true;
    double rho = 1.225, mu = 1.789e-5, a = 340.3;
    double bladeChordScale = 1.0;    // множитель хорды лопасти (исследование чувствительности; 1 — как задано)
    double bladeCdScale = 1.0;       // множитель профильного сопротивления лопасти поверх калибровки (чувствительность CP)
    double driveEfficiency = 0.80;   // мотор + регулятор: P_эл = P_вал / η (стенд Hobbywing V6215: Qω/P_эл 0,75…0,81)
};

// То же с множителями BemtOptions::bladeChordScale и bladeCdScale (калибровка лопасти сохраняется, cdScale × bladeCdScale).
BladeGeom makeBlade(const Rotor& rotor, const BemtOptions& o, int nStations = 24);

// Результат в системе диска: T вдоль оси тяги, H — по x_h (по потоку), Y — по y_h = n × x_h,
// Mx, My — моменты втулки (крен/тангаж диска), Q — момент сопротивления вращению (> 0).
struct BemtResult {
    double T = 0, Q = 0, P = 0, H = 0, Y = 0, Mx = 0, My = 0;
    double CT = 0, CP = 0, eta = 0, J = 0, FM = 0, tipMach = 0;
    double viMean = 0;            // средняя индуктивная скорость в диске, м/с
    std::vector<double> rR, dTdr, dQdr, vi, vt, phiDeg, alphaDeg, Re;
    bool converged = true;
    std::string warning;
};

BemtResult solveBemt(const BladeGeom& b, double omega, const DiskInflow& in, int spin, const BemtOptions& o);

// Обороты для заданной тяги (бисекция по Ω). Возвращает рад/с; 0, если тяга недостижима до omegaMax.
double omegaForThrust(const BladeGeom& b, double thrust, const DiskInflow& in, int spin, const BemtOptions& o,
                      double omegaMax);

// Поза ротора при наклоне: центр диска и ось тяги в системе геометрии.
struct RotorPose { Vec3 hub; Vec3 axis; };
RotorPose rotorPose(const Rotor& r, double tiltDeg);

// Полный расчёт ротора в системе геометрии. airVel — скорость воздуха относительно втулки (м/с, оси геометрии).
RotorResult rotorLoads(const Rotor& rotor, const BladeGeom& b, double tiltDeg, double omega, const Vec3& airVel,
                       const Vec3& momentRef, const BemtOptions& o, BemtResult* raw = nullptr,
                       Vec3* xhOut = nullptr);

}  // namespace vtol::physics
