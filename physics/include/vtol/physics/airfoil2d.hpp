// vtol/physics/airfoil2d.hpp — 2D-анализ профиля.
//
// Метод:
//   невязкое течение — панельный метод с линейным распределением вихрей (Kuethe–Chow),
//     условие Кутты, коэффициенты влияния раскладываются один раз на профиль;
//   пограничный слой — интегральный: Твейтс (ламинарный), огибающая e^N Drela–Giles (переход,
//     параметр nCrit), Хед + Людвиг–Тиллман (турбулентный), отрыв по H;
//   вязко-невязкое взаимодействие — скорость вдува d(Ue·δ*)/ds (слабая связь, 4–8 итераций);
//   отрыв и срыв — модель Кирхгофа (Beddoes–Leishman, статическая) по точке отрыва x_sep/c;
//   сопротивление — Squire–Young + сопротивление давления отрывной зоны;
//   сжимаемость — Прандтль–Глауэрт (до M ≈ 0,7).
#pragma once
#include <array>
#include <memory>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/results.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

struct Pt2 { double x = 0, y = 0; };

// Генерация координат профиля (обход Selig: ЗК → верх → носок → низ → ЗК), доли хорды.
std::vector<Pt2> nacaCoordinates(const std::string& name, int nPanels = 160);  // "NACA 4412", "NACA 0010", "NACA 23012"
std::vector<Pt2> airfoilCoordinates(const Airfoil& af, int nPanels = 160);
// Наибольшая относительная толщина t/c по контуру (кэш по имени и точкам; потокобезопасно).
double airfoilThickness(const Airfoil& af);
// Выше этой толщины airfoil2d без внешних поляр завышает Cl (нет вязкого «раскамберивания» у ЗК):
// против XFOIL при α 4°, Re 1e6: 4418 +10 %, 4424 +26 % (tests/ref/xfoil, README «Ограничения»).
constexpr double kAirfoil2dThickLimit = 0.15;
// Перестроение контура пользователя (файл .dat, точки из CAD): x к [0, 1] без поворота (α от оси x, как XFOIL),
// обход Selig, кубический сплайн по длине дуги, косинусное сгущение к носку и ЗК.
std::vector<Pt2> repanelAirfoil(const std::vector<Pt2>& pts, int nPanels = 160);   // xy или генерация по имени

// Средняя линия (для VLM): z_c(x), dz_c/dx по точкам профиля.
struct CamberLine {
    std::vector<double> x, z, slope;
    double zeroLiftAlphaThin = 0;   // α0 по тонкому профилю, рад
    double cmThin = 0;              // Cm c/4 по тонкому профилю
    double slopeAt(double xc) const { return interp1(x, slope, xc); }
};
CamberLine camberLine(const std::vector<Pt2>& seligPts);

// Результат одной точки 2D-расчёта.
struct Airfoil2DPoint {
    double alphaDeg = 0;
    double cl = 0, cd = 0, cm = 0;
    double clInviscid = 0;
    double cdFriction = 0, cdPressure = 0;
    double xtrTop = 1, xtrBot = 1;     // переход
    double xsepTop = 1, xsepBot = 1;   // отрыв (1 = нет)
    bool converged = true;
    std::vector<double> x, y, cp;      // распределение Cp по контрольным точкам (обход Selig)
};

struct ViscousOptions {
    double Re = 1e6;
    double Mach = 0;
    double nCrit = 9;
    double xtrForcedTop = 1, xtrForcedBot = 1;  // принудительный переход (доля хорды)
    int couplingIterations = 6;
    double Hsep = 2.6;                          // отрыв турбулентного слоя (калибровка — см. README)
    double couplingGain = 0.5;                  // доля вдува (без следа связь завышена; калибровка)
    double kirchhoffExp = 2.0;                  // f_eff = (x_sep/c)^k (калибровка срыва)
    bool viscous = true;
};

// Поле невязкого течения вокруг профиля (первый шаг CFD): скорость и Cp в области вокруг профиля,
// линии тока. Та же панельная модель, что и Cp на контуре: скорость в любой точке — набегающий поток
// плюс индукция всех панелей с линейным вихрем (те же формулы Kuethe–Chow, что и матрица влияния).
// Координаты — доли хорды, оси профиля (носок (0,0), ЗК (1,0)); скорость — доли V∞.
struct FlowFieldOptions {
    double radius = 1.0;      // радиус внешней окружности сетки от середины хорды, хорд
    int rings = 32;           // колец сетки от контура до окружности
    double stretch = 3.0;     // сгущение колец к контуру: f(t) = (e^{k t} − 1)/(e^k − 1)
    int streamlines = 17;     // линий тока; затравки на входной половине окружности
    double streamStep = 0.01;   // шаг интегрирования линий тока (RK4), хорд
};
struct FlowField2D {
    // Сетка O-типа: узел (i, j) с индексом j·nAround + i; i — узлы контура в обходе Kuethe–Chow
    // (низ ЗК → носок → верх ЗК), j = 0 — сам контур, j = nRings — внешняя окружность.
    int nAround = 0, nRings = 0;
    bool closedTE = true;      // ЗК замкнута (первый и последний узлы совпадают)
    std::vector<Pt2> pts, vel; // точки и скорость (доли V∞)
    std::vector<double> cp;    // 1 − |V|² (несжимаемое; Прандтля–Глауэрта здесь нет)
    std::vector<std::vector<Pt2>> streamlines;
    std::vector<std::vector<double>> streamCp;
};

// Решатель для одного профиля. Матрица влияния разложена в конструкторе.
class PanelAirfoil {
public:
    explicit PanelAirfoil(const std::vector<Pt2>& seligPts);
    Airfoil2DPoint solve(double alphaRad, const ViscousOptions& o) const;
    Airfoil2DPoint solveInviscid(double alphaRad) const;
    std::size_t panels() const { return n_; }
    // Невязкое течение: вихри в узлах (доли 2πV∞, обход Kuethe–Chow), скорость в точке, поле.
    std::vector<double> inviscidGamma(double alphaRad) const { return solveGamma(alphaRad, {}); }
    Pt2 velocityAt(const std::vector<double>& gamma, double alphaRad, double x, double y) const;
    bool inside(double x, double y) const;   // точка внутри контура
    FlowField2D flowField(double alphaRad, const FlowFieldOptions& o = {}) const;

private:
    struct Surface;  // для пограничного слоя
    std::vector<double> solveGamma(double alpha, const std::vector<double>& vn) const;
    void loads(const std::vector<double>& gamma, double alpha, std::vector<double>& vt,
               double& cl, double& cm, std::vector<double>& cp) const;

    std::size_t n_ = 0;               // число панелей
    std::vector<double> X_, Y_;       // узлы (обход Kuethe–Chow: низ ЗК → носок → верх ЗК)
    std::vector<double> xc_, yc_, S_, th_;  // контрольные точки, длины, углы панелей
    Matrix AT_;                       // касательные коэффициенты
    LU lu_;                           // нормальные коэффициенты + Кутта
};

// Реализация контракта IAirfoilAnalyzer (поляра в диапазоне углов).
class AirfoilAnalyzer final : public IAirfoilAnalyzer {
public:
    Polar polar(const Airfoil& af, double Re, double Mach, double alphaFromDeg, double alphaToDeg,
                double stepDeg, double nCrit, const ProgressSink& sink) override;
};

}  // namespace vtol::physics
