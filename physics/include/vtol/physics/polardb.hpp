// vtol/physics/polardb.hpp — база поляр сечений на ±180° для VLM, LLT и BEMT.
//
// Для каждого профиля и числа Re: расчёт airfoil2d в рабочем диапазоне углов, далее
// экстраполяция Виттерна–Корригана до ±90° и отражение до ±180° (лопасти в косом обдуве,
// переходный режим, обратное обтекание). Интерполяция по α — линейная, по Re — по log Re.
// Потокобезопасна (общий кэш под мьютексом).
#pragma once
#include <future>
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
    double machData = 0;         // Mach данных таблицы: 0 у airfoil2d, MeasuredPolar::Mach у внешних поляр
    void eval(double alphaRad, double& c_l, double& c_d, double& c_m) const;
};

struct PolarDBOptions {
    double nCrit = 9;
    double cdMax90 = 1.30;      // Cd при 90° (Виттерн: 1.11 + 0.018·AR; 2D-пластина ≈ 2)
    double alphaFromDeg = -16, alphaToDeg = 26, stepDeg = 1;
};

// Внешние поляры профиля (контракт v0.5: Airfoil::polars, строки alpha_deg, cl, cd, cm). Если они заданы,
// база берёт их вместо расчёта airfoil2d в их диапазоне углов: интерполяция по log Re между соседними,
// вне диапазона Re — ближайшая; дальше та же экстраполяция до ±180°.
// Разбор файла поляры XFOIL (PACC) в MeasuredPolar (Re, nCrit, Mach, rows). Бросает std::runtime_error,
// если нет строки Re или точек. Ядро читает файлы само; функция — для тестов и утилит.
MeasuredPolar parseXfoilPolar(const std::string& text);
// Описание источника поляры для сообщений: "NACA 4412: внешняя поляра XFOIL 6.99, Re 1.0e6" или пусто.
std::string polarSourceNote(const Airfoil& af, double Re);

class PolarDB {
public:
    static PolarDB& instance();
    // Поляра для профиля при ближайших расчётных Re (с интерполяцией по log Re).
    void eval(const Airfoil& af, double Re, double Mach, double alphaRad, double& cl, double& cd, double& cm);
    // То же для внутренних циклов (BEMT): поляры узлов сетки Re запоминаются в Lookup, без строк и блокировок.
    struct Lookup {
        explicit Lookup(const Airfoil& a);
        const Airfoil* af;
        std::string key;
        std::vector<std::shared_ptr<const Polar360>> t;  // по узлам reGrid()
    };
    void eval(Lookup& lk, double Re, double Mach, double alphaRad, double& cl, double& cd, double& cm);
    std::shared_ptr<const Polar360> table(const Airfoil& af, double Re);  // на узле сетки Re
    std::shared_ptr<const Polar360> table(const std::string& afKey, const Airfoil& af, double Re);
    // Cl max при произвольном Re: интерполяция по log Re между узлами сетки, как в eval
    // (table() с Re вне сетки строит и кэширует новую поляру — дорого).
    double clMaxAt(const Airfoil& af, double Re);
    static const std::vector<double>& reGrid();
    void setOptions(const PolarDBOptions& o);
    PolarDBOptions options() const;
    void clear();

private:
    std::shared_ptr<const Polar360> build(const Airfoil& af, double Re) const;
    mutable std::mutex m_;
    // ключ → поляра; пока строится — общий shared_future, второй поток ждёт его, а не строит заново
    std::map<std::string, std::shared_future<std::shared_ptr<const Polar360>>> cache_;
    PolarDBOptions opt_;
};

// Ключ профиля (имя + хэш координат и внешних поляр).
std::string airfoilKey(const Airfoil& af);

}  // namespace vtol::physics
