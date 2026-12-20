// vtol/physics/trim.hpp — балансировка горизонтального полёта / висения для любой схемы.
//
// Неизвестные: угол атаки (тангаж при θ = α), входы рулей (sym — в продольной задаче, sym и anti — в полной),
// обороты всех включённых роторов без заданных оборотов. Уравнения: ΣFx, ΣFz, ΣMy = 0 (продольная) или все
// шесть (полная, для отказа мотора и несимметричных схем). Решение — Гаусс–Ньютон с шагом минимальной нормы
// в масштабированных переменных; лишние неизвестные — по TrimOptions::allocation (минимум мощности), ограничения по ходу рулей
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
    // Наклон траектории γ, град (+ подъём, − снижение): тангаж θ = α + γ, вес в связанных осях по θ.
    // 0 — горизонтальный полёт. Нужен для установившегося планирования (отказ мотора в крейсере).
    double gammaDeg = 0;
    // γ — неизвестная (установившееся планирование или подъём при заданных оборотах): ищется в пределах
    // gammaMinDeg…gammaMaxDeg вместо gammaDeg. Результат — TrimResult::gammaDeg.
    bool freeGamma = false;
    double gammaMinDeg = -30, gammaMaxDeg = 30;
    // Крен φ — неизвестная (только с full6): прямолинейный полёт с креном и без скольжения — боковую силу
    // руля направления при несимметричной тяге (отказ мотора) парирует составляющая веса. |φ| ≤ bankMaxDeg
    // (FAR 25.149 допускает до 5°). Результат — TrimResult::bankDeg.
    bool freeBank = false;
    double bankMaxDeg = 10;
    // Лишние неизвестные (роторов больше, чем уравнений): MinPower — минимум P_эл при тяге работающих
    // роторов ≥ 0 (по умолчанию; обороты не ниже нулевой тяги в набегающем потоке); MinNorm — решение шага
    // минимальной нормы от начального приближения (прежнее). Многообразие баланса пологое: мощность найдена
    // с точностью ~1 Вт, а распределение тяги между роторами при этом не определено (±2–3 Н у tilt-tri) —
    // для нагрузок и шума по роторам его без оговорки брать нельзя.
    enum class Allocation { MinPower, MinNorm };
    Allocation allocation = Allocation::MinPower;
    int allocIter = 12;
    // Остановка спуска MinPower: изменение мощности за шаг < allocTolRel·P (и < allocTolRel·500 Вт).
    // 1e-3 — быстро, шум P по гладкому параметру (масса) σ 0.06…0.2 Вт (tilt-tri 20 м/с, зависит от сетки:
    // спуск останавливается на разных шагах, шум по допуску немонотонен); 1e-4 — σ 0.002 Вт, но балансировка
    // примерно вдвое дольше (для чувствительностей конечными разностями).
    double allocTolRel = 1e-3;
};

struct TrimResult {
    bool converged = false, feasible = false;
    double alphaDeg = 0;
    double gammaDeg = 0;                         // наклон траектории (TrimOptions::gammaDeg или найденный)
    double bankDeg = 0;                          // крен (если TrimOptions::freeBank)
    std::map<std::string, double> controlsDeg;   // "<руль>_sym/_anti"
    std::map<std::string, double> rpm;           // по роторам
    std::vector<double> residual;               // Fx, Fz, My [, Fy, Mx, Mz] — Н и Н·м
    AircraftEval eval;
    MassProperties mass;
    std::string note;
};

TrimResult trimAircraft(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, const TrimOptions& to);

// Набор работающих роторов. spec: "all" — все включённые без заданных оборотов (как trimAircraft);
// "auto" — при V ≥ 5 м/с перебрать наборы и взять выполнимый с наименьшей электрической мощностью
// (зеркальные пары роторов включаются и выключаются вместе, чтобы не нарушать симметрию; при V < 5 м/с — all);
// "id1,id2,…" — работают только эти, остальные свободные выключены (enabled = false).
// Выключенный ротор — остановленный, с сопротивлением лопастей (EvalOptions::stoppedRotorCd, см. aero_eval.hpp).
// По умолчанию решатель trim берёт "all": какие винты работают в крейсере — решение о схеме, не решателя.
struct RotorSetTrim {
    TrimResult trim;
    FlightCondition fc;                 // условие с выключенными роторами, по которому найден trim
    std::vector<std::string> used;      // работающие свободные роторы
    double powerAll = -1;               // Вт, мощность при всех роторах (если считалась и выполнима)
    double powerChosen = -1;            // Вт, у выбранного набора
    int tried = 0;                      // сколько наборов просчитано
};
RotorSetTrim trimWithRotorSet(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, const TrimOptions& to,
                              const std::string& spec);

}  // namespace vtol::physics
