// vtol/physics/aero_eval.hpp — сборка аэродинамики всего аппарата в одной рабочей точке:
// роторы (BEMT, взаимные струи), несущие поверхности и тела (VLM + вязкая поправка), обдув струями,
// влияние земли, профильное сопротивление тел, вес. Общая часть решателей vlm / llt / coupled / trim.
#pragma once
#include <map>
#include <string>
#include <vector>

#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"
#include "vtol/mass.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/electric.hpp"
#include "vtol/physics/vlm.hpp"
#include "vtol/results.hpp"

namespace vtol::physics {

struct EvalOptions {
    VlmOptions vlm;
    bool surfaces = true;       // считать поверхности и тела
    bool rotors = false;        // считать роторы
    bool slipstream = false;    // обдув поверхностей струями роторов
    bool viscous = true;        // вязкая поправка полос и профильное сопротивление
    bool fields = false;        // сетки и линии для визуализации
    bool groundEffect = true;   // если fc.heightAboveGround ≥ 0
    double dragAreaExtra = 0;   // дополнительное сопротивление D/q, м² (шасси, антенны…)
    BemtOptions bemt;
    std::string refMode = "ref";  // "ref" — Aircraft::refPoint, "cg" — ЦТ по массам
    // привод: "auto" — модель electric, если у мотора ротора заданы R0 или I0 и есть батарея, иначе КПД
    // bemt.driveEfficiency; "eta" — всегда КПД; "electric" — всегда модель (нули R0/I0 = идеальный мотор)
    std::string drive = "auto";
    ElectricOptions electric;
    // Остановленный (выключенный или без оборотов) винт при V > 0,5 м/с: сопротивление
    // D = q·(Cd·Σ c·dr·cos²β·|cos θ| + 0,05·S_лоп·(1 − |cos θ|)), β — угол установки сечения, θ — угол потока к оси.
    // Лопасть с малым шагом стоит к осевому потоку почти плашмя (cos²β ≈ 1), флюгированная (β ≈ 80–90°) — ребром.
    // Порядок величины по NACA TR-464 (Hartman 1933, зафиксированный винт): T_c = D/(ρV²D²) 0,0227 при β 22°,
    // 0,0014 при 80°. Допущение, не эталон.
    double stoppedRotorCd = 1.0;
    // Шаг округления углов поворотных узлов тел для VLM, град (0 — без округления). Нужен расчёту по времени:
    // каждый новый угол — новая матрица влияния; наклон струи и тяги ротора не округляется.
    double jointQuantDeg = 0;
};

EvalOptions evalOptionsFrom(const std::map<std::string, std::string>& o, const std::string& solverId);

struct RotorEval {
    std::string id;
    bool active = false;
    double omega = 0, tiltDeg = 0;
    RotorPose pose;
    RotorResult result;
    BemtResult raw;
    Slipstream slip;
    double electricPower = 0;
    ElectricPoint electric;          // если привод считался моделью electric (electricModel = true)
    bool electricModel = false;
};

struct AircraftEval {
    PointResult pr;                  // заполненный результат (коэффициенты, силы, роторы, полосы…)
    Wrench aero;                     // сумма аэродинамики + роторов относительно ref
    Vec3 ref;
    double q = 0, V = 0;
    std::vector<RotorEval> rotors;
    VlmSolution vlm;
    double electricPower = 0, shaftPower = 0;
};

// Скорость воздуха относительно аппарата (оси геометрии) с учётом ветра.
Vec3 airVelocity(const FlightCondition& fc);
// Точка моментов.
Vec3 momentRef(const Aircraft& ac, const FlightCondition& fc, const std::string& refMode);
// Углы поворотных узлов тел для VLM: controlName → град, "rotor:<id>" → наклон.
std::map<std::string, double> jointAngles(const Aircraft& ac, const FlightCondition& fc);
// Наклон ротора в рабочей точке (по умолчанию tiltMinDeg).
double rotorTilt(const Rotor& r, const FlightCondition& fc);
// Максимальные обороты ротора, рад/с (Kv·U_max·0,9 при известном моторе и АКБ, иначе по M_конца 0,7).
double rotorOmegaMax(const Aircraft& ac, const Rotor& r, double soundSpeed);

AircraftEval evaluateAircraft(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& opt,
                              const std::map<std::string, double>* omegaOverride = nullptr);

// Вес в осях геометрии при угле тангажа θ и крене φ (м·g, приложен в ЦТ).
Vec3 weightVector(double mass, double theta, double phi);

}  // namespace vtol::physics
