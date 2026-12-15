// vtol/condition.hpp — режим полёта (рабочая точка) и серии. Контракт v0.1.
#pragma once
#include <map>
#include <string>
#include <vector>

#include "vtol/types.hpp"

namespace vtol {

struct Atmosphere {
    double rho = 1.225;     // кг/м³
    double mu = 1.789e-5;   // Па·с
    double a = 340.3;       // м/с
    static Atmosphere isa(double altitudeM);  // реализует core
};

// Состояние одного винта в рабочей точке.
struct RotorState {
    double tiltDeg = 0;       // 0 = крейсер, 90 = висение
    double rpm = 0;           // если 0 и задана thrustN — решатель подбирает обороты
    double thrustN = 0;       // целевая тяга (режим trim), 0 = не задана
    double collectiveDeg = 0; // шаг, если Rotor::variablePitch
    bool enabled = true;      // false = мотор остановлен / отказ (OEI)
};

struct FlightCondition {
    std::string label;                // "крейсер 20 м/с"
    double airspeed = 0;              // V∞, м/с (0 = висение)
    double alphaDeg = 0;              // угол атаки
    double betaDeg = 0;               // скольжение
    Vec3 omega;                       // p, q, r — угловые скорости, рад/с (тело)
    double altitude = 0;              // м
    Atmosphere atm;
    double heightAboveGround = -1;    // м; < 0 = без влияния земли
    std::map<std::string, double> controlsDeg;   // "aileron" -> δ, "ruddervator_sym" -> δ
    std::map<std::string, RotorState> rotors;    // по Rotor::id
    double windSpeed = 0;             // м/с (висение в ветер), направление — windDirDeg
    double windDirDeg = 0;            // 0 = встречный
};

// Серия расчётов: перебор одного или двух параметров.
struct Sweep {
    enum class Param { Alpha, Beta, Airspeed, Tilt, Rpm, Control, HeightAboveGround, Altitude,
                       Geometry };  // Geometry: target = путь параметра проекта, напр. "surfaces/vtail/sections/1/chord"
    Param param = Param::Alpha;
    std::string target;               // для Tilt/Rpm/Control — id ротора или имя руля
    double from = 0, to = 0, step = 1;
};

struct RunCase {
    std::string id;
    FlightCondition base;
    std::vector<Sweep> sweeps;        // 0, 1 или 2 (вложенные)
    std::string solverId;             // "vlm", "llt", "bemt", "panel2d", "rans2d", "coupled" ...
    std::map<std::string, std::string> options;  // параметры решателя (строки, разбирает решатель)
    bool trim = false;                // искать балансировку (α, δ, rpm) — решатель "trim"
};

}  // namespace vtol
