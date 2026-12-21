#pragma once
// Шаг 8 CFD: двумерные уравнения Навье–Стокса для несжимаемой жидкости (ламинарное течение).
// Разнесённая сетка MAC (Harlow–Welch): u — на вертикальных гранях, v — на горизонтальных, p — в центрах ячеек.
// Метод проекции (Chorin): конвекция Адамса–Башфорта 2-го порядка в консервативной центральной форме, явная
// вязкость, уравнение Пуассона для давления решается точно (косинус-преобразование по x + прогонка по y).
// Безразмерный вид: скорость отнесена к U, длина к L, Re = U·L/ν.
// Первый эталон — каверна с подвижной крышкой (Ghia, Ghia, Shin 1982, J. Comput. Phys. 48, 387–411).
#include <vector>

#include "vtol/solver.hpp"

namespace vtol::physics {

struct Cavity2DOptions {
    int n = 64;              // ячеек по стороне (чётное: осевые линии x = 0,5 и y = 0,5 — грани сетки)
    double re = 100;         // число Рейнольдса по крышке и стороне каверны
    double cfl = 0.5;        // запас по шагу: dt = cfl · min(h/U, h²·Re/4)
    double tol = 1e-6;       // установление: max|Δu|/dt < tol
    int maxSteps = 400000;
};

struct Cavity2DResult {
    int n = 0;
    int steps = 0;
    bool converged = false;
    double residual = 0;     // max|Δu|/dt на последнем шаге
    double divMax = 0;       // max|div u|·h после проекции (контроль несжимаемости)
    // u(y) на вертикальной осевой x = 0,5 и v(x) на горизонтальной y = 0,5, со стенками (u = 1 на крышке)
    std::vector<double> y, uCenter, x, vCenter;
    // функция тока ψ (в узлах сетки, ψ = 0 на стенках) и центр главного вихря (минимум ψ)
    double psiMin = 0, vortexX = 0, vortexY = 0;
    // поле в узлах (n + 1)×(n + 1), индекс i + (n + 1)·j, узел (i·h, j·h): скорость и функция тока
    std::vector<double> nodeU, nodeV, nodePsi;
};

Cavity2DResult solveLidDrivenCavity(const Cavity2DOptions& o);

// Шаг 9 CFD: установившееся обтекание кругового цилиндра (симметричное, Re ≲ 45), переменные ψ–ω на
// логарифмически-полярной сетке r = e^ξ (ячейки подобны, сгущение у стенки). Половина плоскости θ ∈ [0, π]
// (θ = 0 — ось следа), длина — радиус a, Re = U·D/ν по диаметру D = 2a.
// ψ: точно (синус-преобразование по θ + прогонка по ξ); ω: построчная релаксация, неявно противопоточная схема
// 1-го порядка с отложенной поправкой до противопоточной 2-го порядка (итог — 2-й порядок). Вихрь на стенке —
// формула Йенсена (2-й порядок). Внешняя граница: ψ = r·sinθ, ω = 0 на входе и ∂ω/∂n = 0 на выходе.
struct Cylinder2DOptions {
    double re = 40;          // по диаметру
    int nTheta = 128;        // ячеек по полуокружности; шаг по ξ равен шагу по θ
    double rOut = 100;       // радиус внешней границы, в радиусах цилиндра
    double tol = 1e-8;       // установление: max|Δω| / max|ω| за итерацию
    int maxIter = 60000;
};

struct Cylinder2DResult {
    int nTheta = 0, nXi = 0, iterations = 0;
    bool converged = false;
    double residual = 0;
    double cd = 0, cdPressure = 0, cdFriction = 0;  // по ½ρU²·D
    double wakeLength = 0;       // длина зоны возвратного течения от кормы, в D
    double separationDeg = 0;    // угол отрыва от задней критической точки, °
    double vortexA = 0, vortexB = 0;  // центр вихря: от кормы по x, в D; расстояние между центрами, в D
    double cpFront = 0, cpBase = 0;   // Cp в передней и задней критических точках
    // на поверхности: θ от задней критической точки (рад), ω на стенке (U/a), Cp
    std::vector<double> theta, omegaWall, cpWall;
    // поле на сетке (i по ξ, j по θ ∈ [0, π]), index = i·(nTheta + 1) + j; r = e^{ξ_i}
    std::vector<double> xi, psi, omega;
};

Cylinder2DResult solveCylinderFlow(const Cylinder2DOptions& o);

// линейная интерполяция таблицы (xs по возрастанию)
double interp1(const std::vector<double>& xs, const std::vector<double>& ys, double x);

// решатель "ns2d" (case = cylinder | cavity): поле течения, линии тока, Cd и параметры следа (ns2d_solver.cpp)
void registerNs2d(SolverRegistry& reg);

}  // namespace vtol::physics
