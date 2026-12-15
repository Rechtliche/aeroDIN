// vtol/physics/loads.hpp — нагрузки на конструкцию несущих поверхностей (решатель "loads").
//
// Перерезывающая сила, изгибающий и крутящий моменты вдоль каждой половины поверхности от
//   * аэродинамики (силы VLM на присоединённых вихрях + вязкие добавки полос: сопротивление, момент cm),
//   * сил на втулках роторов, закреплённых на поверхности (опция rotorMounts),
//   * массы на поверхности (разгрузка инерцией): на каждую массу действует −(m/M)·F_внеш, где F_внеш —
//     все внешние силы, кроме веса (аэродинамика + роторы). Это m·(g − a) для твёрдого тела без углового
//     ускорения: от углов тангажа и крена не зависит.
//
// Оси сечения половины поверхности (у каждой станции свои, по её полосе):
//   eSpan   — по размаху наружу (от корня к концу); на левой половине — к −y;
//   eNormal — нормаль поверхности без отклонений (вверх у крыла, вбок у киля);
//   eChord  — от носка к задней кромке, перпендикулярно eSpan.
// Знаки (одинаковые на обеих половинах):
//   shear   = V·eNormal, V — сумма сил на часть ДАЛЬШЕ станции (к концу): > 0 — подъёмная сила вверх;
//   bending = M·(eSpan × eNormal) — изгиб «конец вверх» положителен (сжатие верхней полки);
//   torsion = M·(eNormal × eChord) — кручение «на кабрирование» (носок к нормали) положительно;
//   M — момент сил дальней части относительно точки упругой оси станции (доля хорды elasticAxis).
// Величины на станции — в середине полосы; полоса считается равномерно нагруженной (её половина берётся
// с плечом 1/4 ширины). Корень (s = 0) — отдельно, в scalars.
#pragma once
#include <map>
#include <string>
#include <vector>

#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"
#include "vtol/results.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

// Полоса половины поверхности: геометрия и приложенная к ней нагрузка.
struct LoadStrip {
    double s = 0;            // координата середины полосы вдоль половины от корня, м (≥ 0)
    double width = 0;        // ширина полосы, м
    double chord = 0;        // м
    Vec3 axisPoint;          // точка упругой оси в середине полосы
    Vec3 eSpan, eNormal, eChord;
    Vec3 force;              // сумма сил на полосу, Н
    Vec3 forcePoint;         // где приложена (для полосы с распределённой нагрузкой — её центр давления)
    Vec3 moment;             // собственный момент полосы (сверх force × плечо), Н·м
};

// Сосредоточенная нагрузка на половину (масса, втулка ротора).
struct PointLoad {
    double s = 0;            // координата вдоль половины от корня, м
    Vec3 point;
    Vec3 force;
    Vec3 moment;
    std::string name;
};

struct HalfLoads {
    std::string key;                 // "<surface>" или "<surface>:left" — как SpanLoad.surfaceId
    std::vector<double> s;           // середины полос
    std::vector<double> shear, shearChord, bending, bendingInPlane, torsion;
    double rootShear = 0, rootShearChord = 0, rootBending = 0, rootBendingInPlane = 0, rootTorsion = 0;
    Vec3 rootForce, rootMoment;      // полные вектор силы и момент (относительно корневой точки оси)
    Vec3 rootPoint;
};

// Интегрирование от конца к корню. strips — в любом порядке (сортируются по s), loads — по s.
// rootPoint — точка упругой оси в корне; оси корня — у полосы с наименьшим s.
HalfLoads integrateHalf(std::vector<LoadStrip> strips, const std::vector<PointLoad>& loads, const Vec3& rootPoint);

// ---- диаграмма V–n (CS-VLA 333–341, ASTM F2245 §4.3): манёвр и порыв по формуле Пратта ----
struct VnInput {
    double mass = 0;          // кг
    double S = 0;             // площадь крыла, м²
    double meanChord = 0;     // средняя геометрическая хорда S/b, м
    double CLalpha = 0;       // 1/рад, аппарат
    double CLmax = 0, CLmin = 0;  // CLmin < 0
    double rho = 1.225;       // плотность на высоте расчёта, кг/м³
    double VC = 0, VD = 0;    // м/с, EAS
    double nPos = 3.8, nNeg = -1.5;   // предельные манёвренные (CS-VLA 337)
    double UdeC = 15.24, UdeD = 7.62; // м/с, EAS
};
struct VnResult {
    double VS1 = 0, VA = 0, VSneg = 0, VG = 0;  // EAS
    double muG = 0, kG = 0;
    double nGustCpos = 0, nGustCneg = 0, nGustDpos = 0, nGustDneg = 0;
    double nDesignPos = 0, nDesignNeg = 0;      // огибающая: max/min манёвра и порыва
    Polyline maneuver, gustPos, gustNeg;        // точки (V_EAS, n, 0)
};
// Приращение перегрузки от порыва Ude при скорости V (EAS): Δn = kG·ρ0·Ude·V·a / (2·W/S).
double prattDeltaN(const VnInput& in, double V, double Ude, double* muG = nullptr, double* kG = nullptr);
VnResult vnDiagram(const VnInput& in);

void registerLoads(SolverRegistry& reg);

}  // namespace vtol::physics
