// vtol/geometry.hpp — модель аппарата. Контракт v0.1.
// Это то, что лежит в файле проекта (*.vtol.json, см. docs/data-format.md).
// Все координаты — в системе геометрии (x назад, y вправо, z вверх), метры.
#pragma once
#include <optional>
#include <string>
#include <vector>

#include "vtol/types.hpp"

namespace vtol {

// Профиль: точки в долях хорды, обход Selig (от задней кромки по верху к носку и по низу назад).
struct Airfoil {
    std::string name;                         // "NACA 4412"
    std::vector<std::array<double, 2>> xy;    // пусто => генерировать по name (NACA 4/5 цифр)
};

struct ControlSurface {
    std::string name;          // "aileron", "ruddervator"
    double hingeChordFrac = 0.75;  // доля хорды оси
    double etaStart = 0, etaEnd = 1;  // доля полуразмаха (по длине панели) начала/конца
    double minDeg = -25, maxDeg = 25;
    double gainSym = 1, gainAnti = 0;  // смешивание: δ = gainSym*sym + gainAnti*anti (для V-оперения)
};

// Сечение несущей поверхности. Положение — передняя кромка.
struct WingSection {
    Vec3 leadingEdge;        // м
    double chord = 0;        // м
    double incidenceDeg = 0; // установка/крутка, + носок вверх
    Airfoil airfoil;
};

// Несущая поверхность: крыло, V-оперение и т. п. Сечения от корня к концу одной половины.
struct LiftingSurface {
    std::string id;                 // "wing", "vtail"
    std::vector<WingSection> sections;
    bool mirrorY = true;            // зеркалить в -y
    std::vector<ControlSurface> controls;
    double roughnessKs = 0;         // эквивалентная шероховатость, м (печать LW-ASA)
    std::optional<double> forcedTransitionXc;  // принудительный переход (доля хорды), если задан
};

// Тело: фюзеляж, гондола. Поперечные сечения — восьмигранник со скосами (как в чертежах).
struct BodyStation {
    double x = 0;        // м
    double halfWidth = 0;
    double zTop = 0, zBottom = 0;
    double chamfer = 0;  // скос 45°, м
};

struct Body {
    std::string id;                     // "fuselage", "nacelle_r"
    Vec3 origin;                        // сдвиг станций
    std::vector<BodyStation> stations;
    bool mirrorY = false;
    std::string meshFile;               // опционально: STL для панельного метода/CFD
};

// Распределение лопасти: r/R, хорда/R, угол установки сечения (градусы).
struct BladeStation {
    double rR = 0, chordR = 0, twistDeg = 0;
    std::string airfoil;  // имя из библиотеки профилей
};

// Винт с узлом наклона.
struct Rotor {
    std::string id;                 // "front_r", "front_l", "rear"
    Vec3 hub;                       // центр диска при tilt = 0 (крейсер)
    Vec3 thrustAxisCruise{-1, 0, 0};// направление тяги при tilt = 0 (тянущий вперёд: -x)
    Vec3 tiltPivot;                 // точка оси наклона
    Vec3 tiltAxis{0, 1, 0};         // ось наклона (поворот по правилу правой руки)
    double tiltMinDeg = 0, tiltMaxDeg = 90;  // 0 = крейсер, 90 = висение
    double diameter = 0;            // м
    int blades = 2;
    int spin = +1;                  // +1 — CCW, если смотреть по направлению тяги сзади; -1 — CW
    double pitchInch = 0;           // номинальный шаг (для генерации лопасти)
    std::vector<BladeStation> blade;// пусто => генерировать по diameter/pitch
    std::string motorId;
};

struct Motor {
    std::string id;           // "V6215-210KV"
    double kv = 0;            // об/мин/В
    double r0 = 0;            // Ом
    double i0 = 0;            // А
    double maxCurrent = 0;    // А
    double mass = 0;          // кг
};

struct Battery {
    std::string id;
    double nominalVoltage = 0, maxVoltage = 0, minVoltage = 0;
    double energyWh = 0;
    double internalResistance = 0;
};

// Точечная масса (одна строка развесовки).
struct MassItem {
    std::string name;
    double mass = 0;     // кг (на одну штуку)
    int count = 1;
    Vec3 position;       // м
    std::string group;   // "propulsion", "structure", "battery", "payload", "avionics"...
    std::string attachedTo;  // id ротора, если масса поворачивается вместе с ним
    std::optional<Mat3> inertiaOwn;  // собственный тензор, кг·м²
};

struct Aircraft {
    std::string name;
    std::string revision;           // "7.4"
    double refArea = 0;             // S, м²
    double refChord = 0;            // САХ, м
    double refSpan = 0;             // b, м
    Vec3 refPoint;                  // точка моментов по умолчанию (номинальный ЦТ)
    std::vector<LiftingSurface> surfaces;
    std::vector<Body> bodies;
    std::vector<Rotor> rotors;
    std::vector<Motor> motors;
    std::vector<Battery> batteries;
    std::vector<MassItem> masses;
};

}  // namespace vtol
