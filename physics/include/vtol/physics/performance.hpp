// vtol/physics/performance.hpp — лётные характеристики аппарата любой схемы в самолётном режиме:
// поляра CL–CD по балансировке, Vs, Kmax и V(Kmax), мощность горизонтального полёта P(V) (электрическая),
// V минимальной мощности, продолжительность и дальность по энергии АКБ, максимальная скороподъёмность.
//
// Расчёт: для каждой скорости сетки — trimAircraft (α, рули, обороты включённых роторов), затем
// аэродинамика без роторов в той же точке (CL, CD) и роторы на максимальных оборотах (избыток тяги).
// Постобработка (analyzePerformance) — чистая функция от таблицы точек: её проверяют точные формулы
// параболической поляры.
#pragma once
#include <string>
#include <vector>

#include "vtol/solver.hpp"

namespace vtol::physics {

struct PerfSample {
    double V = 0;          // м/с, воздушная
    double CL = 0, CD = 0; // аэродинамика без роторов в балансировочной точке
    double powerW = 0;     // электрическая мощность горизонтального полёта, Вт (≤ 0 — нет данных)
    double excessN = 0;    // избыток силы вдоль траектории при максимальной допустимой мощности роторов, Н
    bool excessValid = false;  // excessN посчитан (известен предел мощности моторов)
    double alphaDeg = 0;
    bool feasible = true;  // балансировка найдена
};

struct PerfSummary {
    double CD0 = 0, k = 0, e = 0;          // аппроксимация CD = CD0 + k·CL² по выполнимым точкам
    double Kmax = 0, V_Kmax = 0;           // по таблице с параболическим уточнением
    double Kmax_fit = 0, V_Kmax_fit = 0;   // по аппроксимации: ½√(1/(CD0·k)), V_K = √(2W/(ρS))·(k/CD0)^¼
    double V_minP = 0, Pmin = 0;           // минимум электрической мощности
    double V_bestRange = 0, PoverV_min = 0;// минимум P/V (максимум дальности)
    double endurance_s = 0, range_m = 0;   // по usableEnergyJ
    double rocMax = 0, V_roc = 0;          // м/с: V·sinγ, sinγ = (T − D(L = W·cosγ))/W; NaN — не определён
    double sinGammaMax = 0;                // наибольший sinγ установившегося подъёма по сетке
    bool verticalClimb = false;            // на какой-то V избыток тяги ≥ веса: возможен вертикальный подъём,
                                           // rocMax = NaN (самолётная формула не применима)
    double V_verticalFrom = 1e30;          // наименьшая V сетки с verticalClimb
    bool ok = false;
    std::string note;
};

// W — вес, Н; S — площадь крыла; AR — удлинение для e = 1/(π·AR·k).
PerfSummary analyzePerformance(const std::vector<PerfSample>& s, double W, double rho, double S, double AR,
                               double usableEnergyJ);

// Минимум функции по таблице: узел минимума и парабола по трём соседним точкам. Возвращает (x*, f*).
std::pair<double, double> tableMinimum(const std::vector<double>& x, const std::vector<double>& f);

void registerPerformance(SolverRegistry& reg);

}  // namespace vtol::physics
