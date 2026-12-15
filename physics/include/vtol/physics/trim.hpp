// vtol/physics/trim.hpp — балансировка горизонтального полёта / висения для любой схемы.
//
// Неизвестные: угол атаки (тангаж при θ = α), входы рулей (sym — в продольной задаче, sym и anti — в полной),
// обороты всех включённых роторов без заданных оборотов. Уравнения: ΣFx, ΣFz, ΣMy = 0 (продольная) или все
// шесть (полная, для отказа мотора и несимметричных схем). Решение — Гаусс–Ньютон с шагом минимальной нормы
// в масштабированных переменных (лишние неизвестные распределяются равномерно), ограничения по ходу рулей
// и оборотам. Наклон роторов и поворотных узлов — входные данные (перебор делает ядро: Sweep Tilt).
#pragma once
#include <map>
#include <string>
#include <vector>

#include "vtol/physics/aero_eval.hpp"

namespace vtol::physics {

struct TrimOptions {
    bool full6 = false;          // все шесть уравнений
    int maxIter = 25;
    double tolForce = 0.5;       // Н, но не больше 0.2 % веса
    double tolMoment = 0.05;     // Н·м, но не больше 0.2 % веса × САХ
    double alphaMinDeg = -10, alphaMaxDeg = 20;
    std::vector<std::string> freeControls;  // пусто — все входы рулей с ненулевым коэффициентом
    double massOverride = 0;     // кг, если нет aircraft.masses
};

struct TrimResult {
    bool converged = false, feasible = false;
    double alphaDeg = 0;
    std::map<std::string, double> controlsDeg;   // "<руль>_sym/_anti"
    std::map<std::string, double> rpm;           // по роторам
    std::vector<double> residual;               // Fx, Fz, My [, Fy, Mx, Mz] — Н и Н·м
    AircraftEval eval;
    MassProperties mass;
    std::string note;
};

TrimResult trimAircraft(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, const TrimOptions& to);

}  // namespace vtol::physics
