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
};

// Лопасть из Rotor::blade или генерация по диаметру и шагу (допущение: типичная углепластиковая
// лопасть мультикоптера: хорда 0,165R у 0,25R → 0,075R на конце, постоянный шаг +1°, NACA 4410;
// форма откалибрована по стенду Hobbywing V6215 + 22.1×7.4, тяга ±4 % на 2900…7200 об/мин).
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
    double driveEfficiency = 0.75;   // мотор + регулятор: P_эл = P_вал / η (по стенду Hobbywing, средний газ)
};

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
