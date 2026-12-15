// Профили: генерация NACA 4/5-значных, импорт .dat (Selig и Lednicer), перепанелирование.
// Хранение: замкнутый контур в формате Selig — от задней кромки по верхней поверхности
// к носку и по нижней обратно к задней кромке; хорда нормирована на 1, носок в (0,0).
// Панельный метод треда физики берёт points() как есть.
#pragma once
#include <string>
#include <vector>

#include "vtol/geom/vec.hpp"
#include "vtol/geometry.hpp"

namespace vtol::geom {

struct AirfoilProperties {
    double maxThickness = 0;     // доля хорды
    double xMaxThickness = 0;
    double maxCamber = 0;
    double xMaxCamber = 0;
    double leRadius = 0;         // оценка радиуса носка (по трём точкам у носка)
    double teThickness = 0;      // толщина задней кромки (зазор)
    double area = 0;             // площадь сечения, доля c^2 (для масс и прочности)
};

class AirfoilShape {
public:
    AirfoilShape() = default;
    AirfoilShape(std::string name, std::vector<Vec2> seligPoints);

    // NACA 4-значный: "4412", "0012". closedTE=true — формула с замкнутой кромкой (−0.1036).
    static AirfoilShape naca4(const std::string& digits, int nPanels = 160, bool closedTE = true);
    // NACA 5-значный (только стандартная средняя линия 210..250): "23012".
    static AirfoilShape naca5(const std::string& digits, int nPanels = 160, bool closedTE = true);
    // Разобрать строку "NACA 4412" / "naca23012" / "4412".
    static AirfoilShape fromNacaDesignation(const std::string& s, int nPanels = 160);
    // Файл .dat: формат Selig (одна строка имени, затем x y) или Lednicer (имя, числа точек, верх, низ).
    static AirfoilShape loadDat(const std::string& path);
    static AirfoilShape parseDat(const std::string& text, const std::string& fallbackName = "airfoil");
    void saveDat(const std::string& path) const;  // всегда Selig

    const std::string& name() const { return name_; }
    void setName(std::string n) { name_ = std::move(n); }
    const std::vector<Vec2>& points() const { return pts_; }
    size_t panelCount() const { return pts_.empty() ? 0 : pts_.size() - 1; }

    // Перепанелировать по косинусному закону с n панелями (как PANE в XFOIL, упрощённо):
    // параметризация по длине дуги, сгущение к носку и к задней кромке.
    AirfoilShape repanel(int nPanels, double leClustering = 1.0) const;
    // Нормировать: носок (точка с мин. x) в (0,0), задняя кромка на (1,0), хорда 1.
    AirfoilShape normalized() const;

    // Поверхности как функции x: y верхней и нижней (линейная интерполяция).
    double yUpper(double x) const;
    double yLower(double x) const;
    double camberAt(double x) const { return 0.5 * (yUpper(x) + yLower(x)); }
    double thicknessAt(double x) const { return yUpper(x) - yLower(x); }
    AirfoilProperties properties() const;

    // Отклонение простого закрылка/руля: хвостовая часть x > xHinge поворачивается на deflDeg
    // (положительное — вниз). Шарнир на средней линии. Для VLM/LLT это не нужно (там
    // отклонение задаётся через нормаль), это для 2D панельного метода и CFD.
    AirfoilShape withFlap(double xHinge, double deflDeg) const;

    // Связь с контрактом (vtol::Airfoil): пустой xy => генерируется по имени (NACA 4/5 цифр).
    static AirfoilShape fromContract(const vtol::Airfoil& af, int nPanels = 160);
    vtol::Airfoil toContract() const;

    // Индекс точки носка (мин. x).
    size_t leadingEdgeIndex() const;

private:
    std::string name_;
    std::vector<Vec2> pts_;
};

}  // namespace vtol::geom
