// vtol/physics/vrs.hpp — режим вихревого кольца (VRS) винтов при снижении: граница опасной зоны и проверка
// режимов спуска (в том числе по параметрам ArduPilot QuadPlane).
//
// Всё в долях скорости висения v_h = √(T/(2ρA)) ротора (T — тяга в висении):
//   V_z — скорость вдоль оси тяги (+ подъём, − снижение по оси винта), V_x — в плоскости диска.
//
// Индуктивная скорость v (средняя по диску) — «базовая» модель Johnson (NASA/TP-2005-213477, разд. «Inflow
// model»): теория импульсов v·√(V_x² + (V_z + v)²) = 1 вне эллипса 1,5·V_x² + (2V_z + 3)² < 1, внутри —
// эмпирическая V_z + v = V_z·(a·V_z² − b + c·V_x²), a = 0,373, b = 0,991, c = 0,598 (на краях эллипса при
// V_x = 0 совпадает с теорией импульсов: V_z = −1 → v = 1,618, V_z = −2 → v = 1,0). Ветвь теории импульсов:
// при V_z ≥ −1,5 — рабочее состояние винта (наибольший корень), при V_z < −1,5 — ветряк (наименьший корень).
//
// Граница VRS — критерий Newman et al. (2001, по Johnson TP-2005-213477): вихревое кольцо, когда скорость
// уноса следа √(k²·V_x² + (V_z + v)²) меньше 0,74·v_h; k = 1 — исходный критерий, k = 0,65 — уточнённый
// (рекомендованный 0,60…0,74). При k = 1, V_x = 0 начало VRS: V_z + v = 0,74, v = 1/0,74, V_z = −0,6114.
// Johnson ограничивает зону VRS V_x < 0,95·v_h, по лётным данным Taghizad (ONERA) и Drees влияние VRS
// пропадает около V_x ≈ v_h: при k = 0,65 критерий даёт V_x < 1,14·v_h (консервативно).
//
// Newman с 0,74 совпадает с границей Drees по визуализации (V_z/v_h −0,62…−1,53), но в лётных испытаниях
// пульсации начинаются раньше: Yeates (тандемный вертолёт, по обзору Johnson TP-2005-213477) — V_z/v_h −0,23…−1,25
// при V_x/v_h ≤ 0,67. Второй критерий «ранний» — этот прямоугольник: Warning от раннего начала, Critical —
// от границы Newman; запас к спускам выводится диапазоном (ранний … Newman).
//
// Допущения: тяга ротора при снижении = тяге висения (v_h по балансировке висения); винты не
// взаимодействуют (у близких винтов мультикоптера VRS начинается раньше — по CFD/опытам в литературе
// нет общего правила); вращение аппарата не учитывается. Импеллер (ducted) — граница не проверена.
#pragma once
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

// Индуктивная скорость v/v_h по базовой модели Johnson. empirical (если не null) = точка внутри эллипса.
double vrsInducedVelocity(double Vz, double Vx, bool* empirical = nullptr);

struct VrsCriterion {
    double k = 0.65;        // вес V_x в скорости уноса следа (Newman: 1 — исходный, 0,65 — уточнённый)
    double critical = 0.74; // критическая скорость уноса следа, доли v_h
};

// Скорость уноса следа √(k²V_x² + (V_z + v)²), доли v_h.
double vrsWakeTransport(double Vz, double Vx, const VrsCriterion& c = {});
bool vrsInside(double Vz, double Vx, const VrsCriterion& c = {});

// Границы VRS при данной V_x: наименьшее снижение (onset, V_z < 0 ближе к нулю) и выход (exit, глубже).
// found = false — при этой V_x зоны нет.
struct VrsBand { bool found = false; double onset = 0, exit = 0; };
VrsBand vrsBand(double Vx, const VrsCriterion& c = {});

// Проверка одного ротора в рабочей точке.
struct RotorVrs {
    std::string id;
    double thrustHoverN = 0, vh = 0;   // тяга висения, Н; v_h, м/с
    double Vz = 0, Vx = 0;             // м/с: вдоль оси тяги (+ подъём), в плоскости диска
    double inducedRatio = 0;           // v/v_h
    double wakeTransportRatio = 0;     // скорость уноса следа / v_h
    bool inside = false;
    bool ducted = false;
};

// Ось тяги ротора и скорость воздуха относительно аппарата (оси геометрии) → проверка VRS.
RotorVrs rotorVrsCheck(const std::string& id, double thrustHoverN, double rho, double diameter, const Vec3& thrustAxis,
                       const Vec3& airVelGeom, const VrsCriterion& c = {});

// Аппарат при горизонтальной скорости Vh (м/с, вперёд), снижении Vd (м/с, + вниз) и тангаже pitchDeg:
// скорость воздуха относительно аппарата в осях геометрии (x назад, z вверх).
Vec3 vrsAirVelocity(double Vh, double Vd, double pitchDeg);

// Решатель "vrs": граница вихревого кольца аппарата и проверка спусков. Описание опций — в info().
void registerVrs(SolverRegistry& reg);

}  // namespace vtol::physics
