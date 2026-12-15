// vtol/results.hpp — результаты расчётов. Контракт v0.1.
// Правило: решатель заполняет то, что умеет; пустые поля = «не считалось».
#pragma once
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <cstdint>
#include <vector>

#include "vtol/condition.hpp"
#include "vtol/types.hpp"

namespace vtol {

// Безразмерные коэффициенты в скоростной/связанной системе, как в AVL.
// Моменты: Cl — крен, Cm — тангаж, Cn — рыскание; относительно Aircraft::refPoint (или CG).
struct Coefficients {
    double CL = 0, CD = 0, CY = 0;
    double Cl = 0, Cm = 0, Cn = 0;
    double CDi = 0, CDp = 0;          // индуктивное / профильное

    // v0.4: какие поля посчитаны (0 и «не считалось» различаются). Решатель ставит биты
    // для каждого заполненного поля; filled == 0 — решатель до v0.4, GUI ведёт себя по-старому.
    enum Bit : std::uint16_t { kCL = 1, kCD = 2, kCY = 4, kCl = 8, kCm = 16, kCn = 32, kCDi = 64, kCDp = 128 };
    std::uint16_t filled = 0;
    bool has(Bit b) const { return (filled & b) != 0; }
    void set(Bit b) { filled = static_cast<std::uint16_t>(filled | b); }
};

// Производные устойчивости (1/рад), заполняются при options["derivatives"]="1".
struct StabilityDerivatives {
    double CLa = 0, CYb = 0, Clb = 0;
    double Cma = 0, Cnb = 0;
    double CLq = 0, Cmq = 0, Clp = 0, Cnr = 0, Clr = 0, Cnp = 0;
    std::map<std::string, Coefficients> dControl;   // ∂C/∂δ по каждому рулю
    double neutralPointX = 0;                       // м
    double staticMarginMac = 0;                     // доля САХ: (Xnp − Xcg)/refChord = −Cmα/CLα (Cmα относительно ЦТ)
};

struct RotorResult {
    std::string rotorId;
    double rpm = 0, thrust = 0, torque = 0, power = 0;  // Н, Н·м, Вт
    double CT = 0, CP = 0, efficiency = 0, advanceRatio = 0;
    double figureOfMerit = 0;     // в висении
    double tipMach = 0;
    Wrench hubLoads;              // все силы на втулке, в системе геометрии
    std::vector<double> rR, dTdr, dQdr, inflowAngleDeg, alphaDeg, Re; // по радиусу
    double slipstreamVelocity = 0;  // скорость струи за диском, м/с
};

// Распределение по размаху одной поверхности (для нагрузок и FEM).
struct SpanLoad {
    std::string surfaceId;
    std::vector<double> y, chord, cl, cd, cm, Re, circulation;  // y — вдоль панели, м
    std::vector<double> shear, bendingMoment, torsion;          // Н, Н·м (заполняет loads)
};

// Поляра профиля.
struct PolarPoint { double alphaDeg = 0, cl = 0, cd = 0, cm = 0, xtrTop = 1, xtrBot = 1; };
struct Polar {
    std::string airfoil;
    double Re = 0, Mach = 0, nCrit = 9;
    std::vector<PolarPoint> points;
    std::vector<double> cpX, cp;      // Cp(x/c) для выбранного угла (опционально)
};

// Поле на сетке для 3D-визуализации (VTK unstructured). Индексы вершин с 0.
struct FieldMesh {
    std::string name;                         // "wing_surface", "slice_y0"
    std::vector<Vec3> points;
    std::vector<std::vector<int>> cells;      // полигоны (тр-ки, четырёхугольники) или тетры
    enum class CellKind { Polygon, Tetra, Hexa } kind = CellKind::Polygon;
    std::map<std::string, std::vector<double>> pointScalars;  // "Cp", "p", "|V|"
    std::map<std::string, std::vector<Vec3>> pointVectors;    // "V"
    std::map<std::string, std::vector<double>> cellScalars;
};

// Линии (вихревой след, линии тока).
struct Polyline { std::string name; std::vector<Vec3> points; std::vector<double> scalar; };

// Результат одной рабочей точки.
// v0.3: замечание к конструкции. Программа сама указывает слабые места аппарата
// (неустойчивая спираль, малый запас по срыву, перегрузка мотора в OEI и т. п.),
// а не только печатает числа. Пороги — в docs/CONTRACT.md, «Проверки конструкции».
struct DesignFinding {
    enum class Severity : std::uint8_t { Info, Warning, Critical } severity = Severity::Info;
    std::string code;        // машинный код: "spiral_unstable", "static_margin_low", ...
    std::string category;    // "stability", "performance", "hover", "structure", "control", ...
    std::string text;        // объяснение для человека (русский)
    std::string where;       // к чему относится: "aircraft", "surface:wing", "rotor:front_r", "case:cruise_20"
    double value = 0;        // найденное значение (СИ или безразмерное)
    double threshold = 0;    // порог, с которым сравнивали
    std::string unit;        // единица value/threshold, "" для безразмерных
    std::string suggestion;  // что можно изменить в конструкции
};

struct PointResult {
    FlightCondition condition;
    Status status = Status::Ok;
    Coefficients coeffs;
    Wrench total;                             // размерно, относительно ref
    std::map<std::string, Wrench> byComponent;   // "wing", "vtail", "fuselage", "rotor:front_r"
    std::optional<StabilityDerivatives> derivatives;
    std::vector<RotorResult> rotors;
    std::vector<SpanLoad> spanLoads;
    std::vector<Polar> polars;
    std::vector<FieldMesh> fields;
    std::vector<Polyline> lines;
    std::map<std::string, double> scalars;    // прочее: "power_total_W", "trim_alpha_deg"...
    std::vector<Message> messages;
    std::vector<DesignFinding> findings;  // v0.3: замечания по точке; ядро сливает в CaseResult.findings
};

// Результат RunCase: точки в порядке перебора sweeps (внешний цикл — sweeps[0]).
struct CaseResult {
    std::string caseId;
    std::string solverId;
    std::vector<PointResult> points;
    double wallTimeSec = 0;
    Status status = Status::Ok;
    std::vector<Message> messages;
    std::vector<DesignFinding> findings;  // v0.3: сводка ядра: findings всех точек (без дублей по code+where) + reviewDesign
};

}  // namespace vtol
