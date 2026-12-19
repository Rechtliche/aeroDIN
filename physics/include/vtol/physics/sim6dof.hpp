// vtol/physics/sim6dof.hpp — движение аппарата по времени: твёрдое тело с шестью степенями свободы.
//
// Уравнения (плоская невращающаяся Земля, оси NED, связанные оси X вперёд, Y вправо, Z вниз):
//   m(v̇ + ω×v) = F_аэро+роторы + m·g_тело + F_доп,   I·ω̇ + ω×(I·ω) = M,
//   ṙ_NED = R(q)·v,   q̇ = ½·q⊗(0, ω)   (кватернион тело → NED, без вырождения при θ = ±90°).
// Силы и моменты в каждый момент — evaluateAircraft (VLM + BEMT + струи, как в решателях vlm/coupled/trim)
// относительно текущего ЦТ. Интегрирование — Рунге–Кутта 4, входы (рули, обороты, наклон) держатся на шаге.
//
// Допущения (см. README physics):
//  - аэродинамика квазистационарная: нет членов α̇ и запаздывания следа;
//  - массы пересчитываются по наклону роторов на каждом шаге, но реакция перемещения масс внутри аппарата
//    (dI/dt·ω, движение ЦТ относительно конструкции) не учитывается;
//  - гироскопика роторов: h = Σ I_r·Ω·spin·(−n) (spin +1 — вращение вокруг −n, CONTRACT), в уравнении моментов
//    I·ω̇ + ω×(I·ω + h) + ḣ = M; ḣ — от скорости наклона гондолы и изменения оборотов (входы на шаге).
//    Rotor::inertiaKgM2 = 0 — ротор без гироскопики; обороты — вход (динамика мотора не моделируется);
//  - атмосфера постоянная (fc.atm начального условия).
#pragma once
#include <array>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "vtol/physics/trim.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

struct SimState {
    double t = 0;
    Vec3 posNED;                                // м (z вниз: высота = −z)
    Vec3 vBody;                                 // u, v, w — скорость ЦТ относительно Земли, связанные оси, м/с
    std::array<double, 4> quat{1, 0, 0, 0};     // w, x, y, z: тело → NED
    Vec3 omegaBody;                             // p, q, r, рад/с
};

// Входы на шаге. Ключи — как во FlightCondition: рули "<имя>_sym/_anti" или "<имя>", роторы по Rotor::id.
struct SimInputs {
    std::map<std::string, double> controlsDeg;
    std::map<std::string, RotorState> rotors;
    Vec3 extraForceBody;                        // Н, приложена в ЦТ (связанные оси): упрощённая тяга, внешние силы
    Vec3 extraMomentBody;                       // Н·м
    // скорости изменения входов роторов (для гироскопики ḣ): по Rotor::id, град/с и об/мин/с.
    // InputSchedule::at заполняет их наклоном своих отрезков; контроллер может задать сам.
    std::map<std::string, double> tiltRateDegS, rpmRate;
};

// Программа входов по времени: кусочно-линейные каналы поверх базовых входов.
// Ключи: "ctl:<руль>" (град), "rpm:<id>", "tilt:<id>" (град), "on:<id>" (0/1, ступенька), "fx" / "fz" (Н, extraForceBody).
struct InputSchedule {
    std::map<std::string, std::vector<std::pair<double, double>>> channels;  // (t, значение), t возрастает
    SimInputs at(double t, const SimInputs& base) const;
};

// Обратная связь: входы на шаге по текущему состоянию (автопилот). Если задана, вызывается после программы.
using SimController = std::function<void(const SimState&, SimInputs&)>;

struct SimOptions {
    double dt = 0.01;                // с
    double tEnd = 10;                // с
    int outputEvery = 1;             // каждый n-й шаг в результат
    EvalOptions eval;                // как в решателях (eval.rotors, slipstream…)
    Vec3 windNED;                    // м/с, постоянный ветер
    double altitude0 = 0;            // м над землёй в начале: высота = altitude0 − z_NED
    bool groundEffect = false;       // влияние земли по высоте над землёй
    bool stopAtGround = true;        // остановка при высоте < 0
    double jointQuantDeg = 1.0;      // шаг углов поворотных узлов тел в VLM (иначе на каждом шаге новая матрица)
    double massOverride = 0;         // кг, если нет aircraft.masses
    Mat3 inertiaOverride{};          // кг·м², оси геометрии, если нет aircraft.masses
};

struct SimSample {
    double t = 0;
    SimState s;
    double airspeed = 0, alphaDeg = 0, betaDeg = 0;
    double phiDeg = 0, thetaDeg = 0, psiDeg = 0;
    double height = 0;               // м над землёй
    Vec3 forceBody, momentBody;      // аэро + роторы + доп. (без веса), связанные оси, относительно ЦТ
    Vec3 rotorMomentumBody;          // h роторов, Н·м·с, связанные оси
    double electricPower = 0;        // Вт
    double mass = 0;
    std::map<std::string, double> rpm, tiltDeg, controlsDeg;
};

struct SimResult {
    std::vector<SimSample> samples;
    bool ok = false;                 // дошли до tEnd (или до земли при stopAtGround)
    bool hitGround = false;
    int evaluations = 0;
    std::string note;
};

// Эйлеровы углы (3-2-1) ↔ кватернион, рад.
std::array<double, 4> quatFromEuler(double phi, double theta, double psi);
Vec3 eulerFromQuat(const std::array<double, 4>& q);   // (φ, θ, ψ)

// Горизонтальный полёт по балансировке: θ = α, φ = ψ = 0, скорость V по оси потока.
SimState stateFromTrim(const FlightCondition& fc, double alphaDeg);
// Входы из балансировки (рули, обороты, наклон и включение роторов из fc).
SimInputs inputsFromTrim(const FlightCondition& fc, const TrimResult& tr);

// Производная состояния (для линеаризации и проверок): v̇, ω̇, ṙ, q̇ в порядке
// [u v w p q r x y z qw qx qy qz]. sample (если не null) заполняется силами и параметрами потока.
std::array<double, 13> stateDerivative(const Aircraft& ac, const SimState& s, const SimInputs& in, const FlightCondition& base,
                                       const SimOptions& opt, SimSample* sample = nullptr);

SimResult simulate6dof(const Aircraft& ac, const FlightCondition& base, const SimState& s0, const SimInputs& in0,
                       const InputSchedule* schedule, const SimController* controller, const SimOptions& opt);

// Программа входов строкой (опция inputs решателя "sim6dof"): каналы через ';', в канале
// "<ключ>=t:значение,t:значение,…", t в секундах по возрастанию; ключи как в InputSchedule:
// ctl:<руль>, rpm:<ротор>, tilt:<ротор>, on:<ротор>, fx, fz. Пример: "ctl:elevator=0:0,1:-5,1.5:0;rpm:rear=0:4000".
// Ошибка формата — std::invalid_argument с описанием.
InputSchedule parseInputSchedule(const std::string& text);

// Решатель "sim6dof": балансировка в точке (или условие как есть) → движение по времени по программе входов.
// Выход: линии "ts:<величина>" (точки (t, значение, 0); график, не геометрия) и "sim_trajectory" в осях геометрии
// (x = −север, y = восток от точки старта, z = высота над землёй; scalar = t).
void registerSim6dof(SolverRegistry& reg);

}  // namespace vtol::physics
