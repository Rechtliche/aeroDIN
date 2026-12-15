// vtol/physics/polardb.hpp — база поляр сечений на ±180° для VLM, LLT и BEMT.
//
// Для каждого профиля и числа Re: расчёт airfoil2d в рабочем диапазоне углов, далее
// экстраполяция Виттерна–Корригана до ±90° и отражение до ±180° (лопасти в косом обдуве,
// переходный режим, обратное обтекание). Интерполяция по α — линейная, по Re — по log Re.
// Потокобезопасна (общий кэш под мьютексом).
#pragma once
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/physics/airfoil2d.hpp"

namespace vtol::physics {

struct Polar360 {
    std::string airfoil;
    double Re = 0;
    std::vector<double> alphaDeg, cl, cd, cm;
    // характерные величины рабочего диапазона
    double clAlpha = 2 * kPi;    // 1/рад, линейный участок
    double alpha0Deg = 0;        // угол нулевой подъёмной силы
    double clMax = 0, alphaClMaxDeg = 0, clMin = 0, alphaClMinDeg = 0;
    double cdMin = 0;
    void eval(double alphaRad, double& c_l, double& c_d, double& c_m) const;
};

struct PolarDBOptions {
    double nCrit = 9;
    double cdMax90 = 1.30;      // Cd при 90° (Виттерн: 1.11 + 0.018·AR; 2D-пластина ≈ 2)
    double alphaFromDeg = -16, alphaToDeg = 26, stepDeg = 1;
};

// Внешняя поляра (XFOIL, продувка, справочник) для одного Re. Если для профиля заданы внешние
// поляры, база берёт их вместо расчёта airfoil2d в их диапазоне углов (интерполяция по log Re
// между ними, вне диапазона Re — ближайшая), дальше та же экстраполяция до ±180°.
struct MeasuredPolar {
    std::string airfoil;   // имя профиля, как в Airfoil::name
    double Re = 0;
    std::vector<double> alphaDeg, cl, cd, cm;
    std::string source;    // "XFOIL 6.99, nCrit 9", "NACA TR 824" — для отчёта
};
// Разбор файла поляры XFOIL (PACC). Бросает std::runtime_error, если нет строки Re или точек.
MeasuredPolar parseXfoilPolar(const std::string& text, const std::string& airfoilName);

class PolarDB {
public:
    static PolarDB& instance();
    // Поляра для профиля при ближайших расчётных Re (с интерполяцией по log Re).
    void eval(const Airfoil& af, double Re, double Mach, double alphaRad, double& cl, double& cd, double& cm);
    std::shared_ptr<const Polar360> table(const Airfoil& af, double Re);  // на узле сетки Re
    static const std::vector<double>& reGrid();
    void setOptions(const PolarDBOptions& o);
    PolarDBOptions options() const;
    void clear();
    // Внешние поляры: добавление сбрасывает кэш этого профиля.
    void addMeasured(const MeasuredPolar& p);
    void clearMeasured();
    bool hasMeasured(const std::string& airfoilName) const;

private:
    std::shared_ptr<const Polar360> build(const Airfoil& af, double Re) const;
    mutable std::mutex m_;
    std::map<std::string, std::shared_ptr<const Polar360>> cache_;
    std::map<std::string, std::vector<MeasuredPolar>> measured_;  // по имени профиля, по возрастанию Re
    PolarDBOptions opt_;
};

// Ключ профиля (имя + хэш координат).
std::string airfoilKey(const Airfoil& af);

}  // namespace vtol::physics
